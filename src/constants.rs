pub const ISOM_GTF_SCHEMA: &str = "1";
// pub const ISOMX_VERSION: u32 = 4;
// pub const ISOMS_VERSION: u32 = 3;

pub const MOTIFS: &[&[u8]] = &[
    b"AATAAA", b"ATTAAA", b"AGTAAA", b"TATAAA", b"CATAAA", b"GATAAA", b"AATATA", b"AATACA",
    b"AATAGA", b"AAAAAG", b"ACTAAA", b"AAGAAA", b"AATGAA", b"TTTAAA", b"AAAACA", b"GGGGCT",
];

/// Default `--index-buckets`: GTF sort buckets used when building an index.
pub const DEFAULT_INDEX_BUCKETS: usize = 32;

pub const INDEX_BUCKETS_HELP: &str = "Temporary buckets for sorting a GTF during indexing (1-512); does not change the index. More buckets use less memory but open more files. If you hit \"Too many open files\" (often a 1024 limit), lower this or run `ulimit -n 65536` first";
