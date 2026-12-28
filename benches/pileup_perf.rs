use criterion::{Criterion, criterion_group, criterion_main};
use extended_htslib::bam::{
    FetchDefinition,
    pileup::{RustPileupConfig, RustPileups},
};
use std::{
    path::PathBuf,
    process::{Command, Stdio},
    time::Duration,
};

fn run_samtools(region: &str, fasta: &str, bam: &str) {
    let status = Command::new("samtools")
        .args([
            "mpileup",
            "--reverse-del",
            "-a",
            "-B",
            "-Q",
            "0",
            "-q",
            "0",
            "-r",
            region,
            "-f",
            fasta,
            bam,
        ])
        .stdin(Stdio::null())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .unwrap();
    assert!(status.success());
}

fn run_rustpileups(contig: &'static [u8], start: i64, end: i64, fasta: &str, bam: &str) {
    let pileup = RustPileups::new(
        PathBuf::from(bam),
        None,
        Some(PathBuf::from(fasta)),
        None,
        FetchDefinition::RegionString(contig, start, end),
        RustPileupConfig::default(),
    )
    .unwrap();
    std::hint::black_box(pileup);
}

fn criterion_benchmark(c: &mut Criterion) {
    let mut small = c.benchmark_group("small_data");
    small
        .sample_size(10)
        .measurement_time(Duration::from_secs(2));
    small.bench_function("samtools", |bencher| {
        bencher.iter(|| {
            run_samtools(
                "chr14:99812480-99815480",
                "test/locus.fasta",
                "test/locus.bam",
            );
        });
    });
    small.bench_function("rustpileups", |bencher| {
        bencher.iter(|| {
            run_rustpileups(
                b"chr14",
                99812480,
                99815480,
                "test/locus.fasta",
                "test/locus.bam",
            );
        });
    });
    small.finish();

    let mut large = c.benchmark_group("large_data_long_region");
    large
        .sample_size(10)
        .measurement_time(Duration::from_secs(2));
    large.bench_function("samtools", |bencher| {
        bencher.iter(|| {
            run_samtools(
                "chr14:99777480-99877480",
                "test/locus.fasta",
                "test/locus.bam",
            );
        });
    });
    large.bench_function("rustpileups", |bencher| {
        bencher.iter(|| {
            run_rustpileups(
                b"chr14",
                99777480,
                99877480,
                "test/locus.fasta",
                "test/locus.bam",
            );
        });
    });
    large.finish();
}

criterion_group!(benches, criterion_benchmark);
criterion_main!(benches);
