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

fn testpileup<T>(chr: T, start: i64, end: i64)
where
    T: AsRef<[u8]>,
{
    let bam = PathBuf::from("test/locus.bam");
    let fasta = PathBuf::from("test/locus.fasta");
    // samtools mpileup --reverse-del -a -B -Q 0 -q 0 -r "chr14:99848516-99877480" -f test/locus.fasta test/locus.bam > test/locus.pileup
    let pos = FetchDefinition::RegionString(chr.as_ref(), start, end);
    let config = RustPileupConfig::default();
    let _ = RustPileups::new(bam, None, Some(fasta), None, pos, config).unwrap();
}

fn criterion_benchmark(_c: &mut Criterion) {
    let mut c = Criterion::default()
        .sample_size(40)
        .measurement_time(Duration::new(100, 0));
    let mut group = c.benchmark_group("pileup");

    group.bench_function(format!("commandbash"), |bencher| {
        let iter = (99877480 - (99877480 - 99848516) * 40..99877480)
            .into_iter()
            .step_by(99877480 - 99848516)
            .collect::<Vec<i64>>();
        let mut iterlist = iter.windows(2).into_iter();
        bencher.iter_batched(
            || iterlist.next(),
            |elem| {
                let (start, end) = match elem {
                    Some(a) => (a.first().unwrap(), a.last().unwrap()),
                    None => return,
                };
                let st = Command::new("samtools")
                    .stdin(Stdio::null())
                    .stdout(Stdio::null())
                    .stderr(Stdio::null())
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
                        &format!("chr14:{start}-{end}"),
                        "-f",
                        "test/locus.fasta",
                        "test/locus.bam",
                    ])
                    .status()
                    .unwrap();
                assert!(st.success());
            },
            criterion::BatchSize::SmallInput,
        );
    });
    group.bench_function(format!("rustpileup"), |bencher| {
        let iter = (99877480 - (99877480 - 99848516) * 40..99877480)
            .into_iter()
            .step_by(99877480 - 99848516)
            .collect::<Vec<i64>>();
        let mut iterlist = iter.windows(2).into_iter();
        bencher.iter_batched(
            || iterlist.next(),
            |elem| {
                let (start, end) = match elem {
                    Some(a) => (a.first().unwrap(), a.last().unwrap()),
                    None => return,
                };
                testpileup("chr14".as_bytes(), *start, *end);
            },
            criterion::BatchSize::LargeInput,
        );
    });
    group.finish();
}

criterion_group!(benches, criterion_benchmark);
criterion_main!(benches);
