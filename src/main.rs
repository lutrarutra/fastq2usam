use clap::{CommandFactory, Parser};
use crossbeam_channel::{bounded, Receiver, Sender};
use lazy_static::lazy_static;
use needletail::parse_fastx_file;
use regex::Regex;
use std::collections::HashSet;
use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::thread;
use std::time::Instant;

// =====================================================================
// Static Lookup Table for Reverse Complementing FASTQ Arrays
// =====================================================================
const COMPLEMENT: [u8; 256] = {
    let mut comp = [0; 256];
    let mut i = 0;
    while i < 256 {
        comp[i] = i as u8;
        i += 1;
    }
    comp[b'A' as usize] = b'T'; comp[b'a' as usize] = b't';
    comp[b'C' as usize] = b'G'; comp[b'c' as usize] = b'g';
    comp[b'G' as usize] = b'C'; comp[b'g' as usize] = b'c';
    comp[b'T' as usize] = b'A'; comp[b't' as usize] = b'a';
    comp[b'N' as usize] = b'N'; comp[b'n' as usize] = b'n';
    comp
};

// =====================================================================
// CLI Definition
// =====================================================================
#[derive(Parser, Debug)]
#[command(
    name = "fastq2ubam",
    about = "Convert single or paired FASTQ files to Unaligned BAM/SAM formats using compound slicing",
    version
)]
#[command(group(
    clap::ArgGroup::new("inputs")
        .required(true)
        .multiple(true)
        .args(["r1", "r2", "i1", "i2"])
))]
struct Cli {
    /// Path to the R1 fastq-file (optional)
    #[arg(long, short = '1')]
    r1: Option<String>,

    /// Path to the R2 fastq-file (optional)
    #[arg(long, short = '2')]
    r2: Option<String>,


    /// Path to the I1 fastq-file (optional)
    #[arg(long)]
    i1: Option<String>,

    /// Path to the I2 fastq-file (optional)
    #[arg(long)]
    i2: Option<String>,

    #[arg(long, short = 's', default_value = "Sample")]
    sample: String,

    /// Compound expression defining how to construct the SEQ field (e.g. "R1[0:100]+I1+R2[50:100][rev]"). Will automatically construct a corresponding QUAL expression.
    /// Additional [rc] or [rev] modifiers can be used to reverse-complement or reverse the extracted sequence for tag values, respectively.
    #[arg(long)]
    seq: Option<String>,
    
    /// Custom tags to add to each read, defined as "XX:expr" where XX is the 2-letter tag name and expr is a compound expression (e.g. "MI:r2[:10]") defining how to construct the tag value.
    /// Additional [rc] or [rev] modifiers can be used to reverse-complement or reverse the extracted sequence for tag values, respectively.
    #[arg(long, short = 't')]
    tag: Vec<String>,

    #[arg(long, short = 'o', default_value = "-")]
    output: String,

    /// Number of worker threads (Defaults to all available CPU cores)
    #[arg(long)]
    threads: Option<usize>,

    /// Output progress and speed metrics to stderr
    #[arg(long, default_value_t = true, action = clap::ArgAction::Set)]
    progress: bool,
}

// =====================================================================
// Compound Expression Engine
// =====================================================================
#[derive(Clone, Debug, Copy, PartialEq)]
enum Source { R1, R2, I1, I2, QR1, QR2, QI1, QI2 }

#[derive(Clone, Debug, Copy, PartialEq)]
enum Modifier { None, Rev, Rc }

#[derive(Clone, Debug)]
struct Expr {
    source: Source,
    start: usize,
    end: Option<usize>,
    modifier: Modifier,
}

#[derive(Clone, Debug)]
struct CompoundExpr(Vec<Expr>);

impl CompoundExpr {
    fn parse(input: &str) -> Result<Self, String> {
        let mut exprs = Vec::new();
        for part in input.split('+') {
            exprs.push(Expr::parse(part.trim())?);
        }
        Ok(CompoundExpr(exprs))
    }

    fn to_qual_expr(&self) -> Self {
        CompoundExpr(self.0.iter().map(|e| e.to_qual_expr()).collect())
    }

    fn extract(&self, rec: &FastqRecord, buffer: &mut Vec<u8>) {
        for expr in &self.0 {
            expr.extract(rec, buffer);
        }
    }
}

impl Expr {
    fn parse(input: &str) -> Result<Self, String> {
        lazy_static! {
            static ref RE: Regex =
                Regex::new(r"^(?i)(?P<src>r[12]|i[12]|q[12]|qr[12]|qi[12])(?:\[(?P<start>\d+)?(?::(?P<end>\d+)?)?\])?(?:\[(?P<mod>rc|rev)\])?$")
                    .unwrap();
        }

        let caps = RE.captures(input).ok_or_else(|| format!("Invalid expression schema: '{}'", input))?;

        let source = match caps.name("src").unwrap().as_str().to_lowercase().as_str() {
            "r1" => Source::R1, "r2" => Source::R2,
            "i1" => Source::I1, "i2" => Source::I2,
            "q1" | "qr1" => Source::QR1, "q2" | "qr2" => Source::QR2,
            "qi1" => Source::QI1, "qi2" => Source::QI2,
            _ => unreachable!(),
        };

        let start = caps.name("start").map_or(0, |m| m.as_str().parse().unwrap());
        let end = caps.name("end").map(|m| m.as_str().parse().unwrap());
        
        let modifier = match caps.name("mod").map(|m| m.as_str().to_lowercase()) {
            Some(m) if m == "rc" => Modifier::Rc,
            Some(m) if m == "rev" => Modifier::Rev,
            _ => Modifier::None,
        };

        Ok(Self { source, start, end, modifier })
    }

    fn to_qual_expr(&self) -> Self {
        let qual_source = match self.source {
            Source::R1 => Source::QR1, Source::R2 => Source::QR2,
            Source::I1 => Source::QI1, Source::I2 => Source::QI2,
            other => other,
        };

        let qual_mod = match self.modifier {
            Modifier::Rc | Modifier::Rev => Modifier::Rev,
            Modifier::None => Modifier::None,
        };

        Self { source: qual_source, start: self.start, end: self.end, modifier: qual_mod }
    }

    fn extract(&self, rec: &FastqRecord, buffer: &mut Vec<u8>) {
        let src = match self.source {
            Source::R1 => &rec.r1, Source::R2 => &rec.r2,
            Source::I1 => &rec.i1, Source::I2 => &rec.i2,
            Source::QR1 => &rec.q1, Source::QR2 => &rec.q2,
            Source::QI1 => &rec.qi1, Source::QI2 => &rec.qi2,
        };

        let len = src.len();
        if len == 0 { return; }

        let start = self.start.min(len);
        let end = self.end.unwrap_or(len).min(len);
        let slice = if start <= end { &src[start..end] } else { &[] };

        match self.modifier {
            Modifier::None => buffer.extend_from_slice(slice),
            Modifier::Rev => buffer.extend(slice.iter().rev()),
            Modifier::Rc => {
                if matches!(self.source, Source::QR1 | Source::QR2 | Source::QI1 | Source::QI2) {
                    buffer.extend(slice.iter().rev());
                } else {
                    buffer.extend(slice.iter().rev().map(|&b| COMPLEMENT[b as usize]));
                }
            }
        }
    }
}

// =====================================================================
// Main Execution
// =====================================================================
struct FastqRecord {
    id: Vec<u8>,
    r1: Vec<u8>, q1: Vec<u8>,
    r2: Vec<u8>, q2: Vec<u8>,
    i1: Vec<u8>, qi1: Vec<u8>,
    i2: Vec<u8>, qi2: Vec<u8>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut cli = Cli::parse();

    // Dynamically resolve threads: Use provided args OR auto-detect max available
    let num_threads = cli.threads.unwrap_or_else(|| {
        std::thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(4) // Safe fallback in restricted environments
    });

    let active_inputs = [
        ("r1", cli.r1.is_some()), ("r2", cli.r2.is_some()),
        ("i1", cli.i1.is_some()), ("i2", cli.i2.is_some()),
    ].into_iter().filter(|&(_, active)| active).collect::<Vec<_>>();

    let seq_input = match cli.seq.clone() {
        Some(seq) => seq,
        None => {
            if active_inputs.len() > 1 {
                let mut cmd = Cli::command();
                cmd.error(clap::error::ErrorKind::MissingRequiredArgument,
                    "The '--seq' argument is strictly required when multiple inputs are provided."
                ).exit();
            } else {
                active_inputs[0].0.to_string()
            }
        }
    };

    let seq_expr = CompoundExpr::parse(&seq_input)?;
    let qual_expr = seq_expr.to_qual_expr(); 
    
    let mut tags = Vec::new();
    for t in &cli.tag {
        let parts: Vec<&str> = t.splitn(2, ':').collect();
        if parts.len() != 2 || parts[0].len() != 2 {
            return Err(format!("Tag must be 'XX:expr', got: {}", t).into());
        }
        tags.push((parts[0].to_string(), CompoundExpr::parse(parts[1])?));
    }

    let mut used_files = HashSet::new();

    let mut validate_source = |src: Source| {
        let (name, is_provided) = match src {
            Source::R1 | Source::QR1 => { used_files.insert("r1"); ("r1", cli.r1.is_some()) },
            Source::R2 | Source::QR2 => { used_files.insert("r2"); ("r2", cli.r2.is_some()) },
            Source::I1 | Source::QI1 => { used_files.insert("i1"); ("i1", cli.i1.is_some()) },
            Source::I2 | Source::QI2 => { used_files.insert("i2"); ("i2", cli.i2.is_some()) },
        };
        if !is_provided {
            let mut cmd = Cli::command();
            cmd.error(
                clap::error::ErrorKind::MissingRequiredArgument,
                format!("An expression references '{}', but the '--{}' file was not provided.", name, name)
            ).exit();
        }
    };

    for expr in &seq_expr.0 { validate_source(expr.source); }
    for (_, tag_ex) in &tags {
        for expr in &tag_ex.0 { validate_source(expr.source); }
    }

    if cli.r1.is_some() && !used_files.contains("r1") {
        eprintln!("[WARNING] '--r1' was provided but is never referenced. Ignoring file to save I/O.");
        cli.r1 = None;
    }
    if cli.r2.is_some() && !used_files.contains("r2") {
        eprintln!("[WARNING] '--r2' was provided but is never referenced. Ignoring file to save I/O.");
        cli.r2 = None;
    }
    if cli.i1.is_some() && !used_files.contains("i1") {
        eprintln!("[WARNING] '--i1' was provided but is never referenced. Ignoring file to save I/O.");
        cli.i1 = None;
    }
    if cli.i2.is_some() && !used_files.contains("i2") {
        eprintln!("[WARNING] '--i2' was provided but is never referenced. Ignoring file to save I/O.");
        cli.i2 = None;
    }

    let (tx_reads, rx_reads): (Sender<Vec<FastqRecord>>, Receiver<Vec<FastqRecord>>) = bounded(100);
    let (tx_sam, rx_sam): (Sender<Vec<u8>>, Receiver<Vec<u8>>) = bounded(100);

    let out_path = cli.output.clone();
    let sample_name = cli.sample.clone();
    let writer_handle = thread::spawn(move || {
        let out: Box<dyn Write> = if out_path == "-" { Box::new(io::stdout()) } else { Box::new(File::create(out_path).unwrap()) };
        let mut writer = BufWriter::with_capacity(1024 * 1024, out);

        writeln!(writer, "@HD\tVN:1.6\tSO:unsorted").unwrap();
        writeln!(writer, "@RG\tID:{}\tSM:{}", sample_name, sample_name).unwrap();
        writeln!(writer, "@PG\tID:fastq2ubam\tPN:fastq2ubam\tVN:1.0.0").unwrap();

        for chunk in rx_sam { writer.write_all(&chunk).unwrap(); }
    });

    let mut worker_handles = Vec::new();
    for _ in 0..num_threads {
        let rx = rx_reads.clone();
        let tx = tx_sam.clone();
        let (seq_ex, qual_ex, tag_defs, sample) = (seq_expr.clone(), qual_expr.clone(), tags.clone(), cli.sample.clone());

        let handle = thread::spawn(move || {
            let mut buf = Vec::with_capacity(1024 * 1024);
            for chunk in rx {
                buf.clear();
                for rec in chunk {
                    let id = rec.id.split(|&b| b == b' ').next().unwrap_or(&rec.id);
                    buf.extend_from_slice(id);
                    buf.extend_from_slice(b"\t4\t*\t0\t0\t*\t*\t0\t0\t");

                    let seq_start = buf.len();
                    seq_ex.extract(&rec, &mut buf);
                    if buf.len() == seq_start { buf.push(b'*'); }
                    buf.push(b'\t');

                    let qual_start = buf.len();
                    qual_ex.extract(&rec, &mut buf);
                    if buf.len() == qual_start { buf.push(b'*'); }

                    buf.extend_from_slice(b"\tRG:Z:");
                    buf.extend_from_slice(sample.as_bytes());

                    for (tag_name, tag_ex) in &tag_defs {
                        let tag_start = buf.len();
                        buf.extend_from_slice(b"\t");
                        buf.extend_from_slice(tag_name.as_bytes());
                        buf.extend_from_slice(b":Z:");
                        
                        let val_start = buf.len();
                        tag_ex.extract(&rec, &mut buf);
                        
                        if buf.len() == val_start { buf.truncate(tag_start); }
                    }
                    buf.push(b'\n');
                }
                tx.send(buf.clone()).unwrap();
            }
        });
        worker_handles.push(handle);
    }
    drop(tx_sam);

    let mut r_r1 = cli.r1.as_ref().map(|p| parse_fastx_file(p).unwrap());
    let mut r_r2 = cli.r2.as_ref().map(|p| parse_fastx_file(p).unwrap());
    let mut r_i1 = cli.i1.as_ref().map(|p| parse_fastx_file(p).unwrap());
    let mut r_i2 = cli.i2.as_ref().map(|p| parse_fastx_file(p).unwrap());

    let mut chunk = Vec::with_capacity(5_000);
    let mut total_reads = 0usize;
    let start_time = Instant::now();
    
    if cli.progress {
        eprintln!("[INFO] Starting processing using {} threads...", num_threads);
    }

    loop {
        let mut hit_eof = false;

        let mut read_data = |reader: &mut Option<Box<dyn needletail::FastxReader>>, name: &str| -> Result<(Vec<u8>, Vec<u8>, Vec<u8>), String> {
            if let Some(r) = reader.as_mut() {
                if let Some(res) = r.next() {
                    match res {
                        Ok(rec) => return Ok((rec.id().to_vec(), rec.seq().into_owned(), rec.qual().map(|q| q.to_vec()).unwrap_or_default())),
                        Err(e) => return Err(format!("Malformed FASTQ in {}: {}", name, e)),
                    }
                } else { 
                    hit_eof = true; 
                }
            }
            Ok((Vec::new(), Vec::new(), Vec::new()))
        };

        let (id1, r1, q1) = read_data(&mut r_r1, "--r1")?;
        let (id2, r2, q2) = read_data(&mut r_r2, "--r2")?;
        let (idi1, i1, qi1) = read_data(&mut r_i1, "--i1")?;
        let (idi2, i2, qi2) = read_data(&mut r_i2, "--i2")?;

        if hit_eof { break; }

        let id = if !id1.is_empty() { id1 } else if !id2.is_empty() { id2 } else if !idi1.is_empty() { idi1 } else { idi2 };

        chunk.push(FastqRecord { id, r1, q1, r2, q2, i1, qi1, i2, qi2 });

        total_reads += 1;
        
        if cli.progress && total_reads % 1_000_000 == 0 {
            let elapsed_min = start_time.elapsed().as_secs_f64() / 60.0;
            let rpm = (total_reads as f64 / elapsed_min).round() as u64;
            eprintln!("[PROGRESS] Processed {} reads ({} reads/min)...", total_reads, rpm);
        }

        if chunk.len() >= 5_000 { tx_reads.send(std::mem::take(&mut chunk)).unwrap(); }
    }

    if !chunk.is_empty() { tx_reads.send(chunk).unwrap(); }

    drop(tx_reads);
    for handle in worker_handles { handle.join().unwrap(); }
    writer_handle.join().unwrap();

    if cli.progress {
        let elapsed_min = start_time.elapsed().as_secs_f64() / 60.0;
        let rpm = if elapsed_min > 0.0 { (total_reads as f64 / elapsed_min).round() as u64 } else { 0 };
        eprintln!("[INFO] Completed! Total reads processed: {} (Avg: {} reads/min)", total_reads, rpm);
    }

    Ok(())
}