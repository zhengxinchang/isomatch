//! `##ISOM <TAG> ...` header lines: collect, update and write them in a fixed order.
//!
//! Records keep the raw text after `<TAG>`, so lines read from an input (including
//! tags unknown to this version) are written back unchanged.

use std::collections::HashMap;
use std::io::{self, BufRead, Write};
use std::path::{Path, PathBuf};

use thiserror::Error;

use crate::constants::ISOM_GTF_SCHEMA;
use crate::utils::{open_file_bufread, parse_header_value};

#[derive(Error, Debug)]
pub enum HeaderError {
    #[error("No ##ISOM <SAMPLE> header found; is this an isomatch merged GTF?")]
    NoSample,

    #[error("Missing {key} in ISOM sample header: {line}")]
    MissingSampleValue { key: String, line: String },

    #[error("Invalid ISOM sample id {id}: expected S<n> with n > 0")]
    InvalidSampleId { id: String },

    #[error("Duplicated ISOM sample id {id}")]
    DuplicatedSampleId { id: String },
}

#[derive(Clone, Debug)]
pub struct IsomSample {
    /// base name of the input path in the SAMPLE header
    pub file_name: String,
}

/// Output order of known tags; unknown tags go between FORMAT and COMMAND.
const TAG_ORDER: &[&str] = &["VERSION", "SAMPLE", "FORMAT", "COMMAND"];

#[derive(Debug, Clone)]
pub struct IsomRecord {
    pub tag: String,
    /// text after `<TAG> `, e.g. `ID="ISOM_EXONS"; Description="...";`
    pub body: String,
}

impl IsomRecord {
    /// build a record from key/value pairs: `k1="v1"; k2="v2";`
    pub fn new(tag: &str, fields: &[(&str, &str)]) -> Self {
        let body = fields
            .iter()
            .map(|(k, v)| format!("{k}=\"{}\";", v.replace('\\', "\\\\").replace('"', "\\\"")))
            .collect::<Vec<_>>()
            .join(" ");
        Self {
            tag: tag.to_string(),
            body,
        }
    }

    pub fn get(&self, key: &str) -> Option<String> {
        parse_header_value(&self.body, key)
    }

    fn rank(&self) -> usize {
        match TAG_ORDER.iter().position(|t| *t == self.tag) {
            Some(3) => 4, // COMMAND
            Some(i) => i,
            None => 3,
        }
    }
}

#[derive(Debug, Default)]
pub struct IsomHeader {
    /// non-ISOM `#` lines, kept in input order before ISOM lines
    others: Vec<String>,
    records: Vec<IsomRecord>,
}

impl IsomHeader {
    /// read the leading `#` lines of a GTF
    pub fn read<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        let mut header = Self::default();
        let mut reader = open_file_bufread(path)?;
        let mut line = String::new();
        while reader.read_line(&mut line)? != 0 && line.starts_with('#') {
            header.add_line(&line);
            line.clear();
        }
        Ok(header)
    }

    /// add one `#` line read from an input
    pub fn add_line(&mut self, line: &str) {
        let line = line.trim_end_matches(['\r', '\n']);
        let parsed = line
            .strip_prefix("##ISOM <")
            .and_then(|rest| rest.split_once('>'));
        match parsed {
            Some((tag, body)) => self.records.push(IsomRecord {
                tag: tag.to_string(),
                body: body.trim_start().to_string(),
            }),
            None => self.others.push(line.to_string()),
        }
    }

    pub fn iter<'a>(&'a self, tag: &'a str) -> impl Iterator<Item = &'a IsomRecord> {
        self.records.iter().filter(move |r| r.tag == tag)
    }

    pub fn push(&mut self, record: IsomRecord) {
        self.records.push(record);
    }

    /// replace the record of `tag` whose `key` equals `value` in place, or append it
    pub fn upsert(&mut self, key: &str, value: &str, record: IsomRecord) {
        match self
            .records
            .iter_mut()
            .find(|r| r.tag == record.tag && r.get(key).as_deref() == Some(value))
        {
            Some(r) => *r = record,
            None => self.records.push(record),
        }
    }

    /// add a VERSION line for the running program if there is none
    pub fn ensure_version(&mut self) {
        if self.iter("VERSION").next().is_none() {
            self.push(IsomRecord::new(
                "VERSION",
                &[
                    ("version", env!("CARGO_PKG_VERSION")),
                    ("program", env!("CARGO_PKG_NAME")),
                    ("schema", ISOM_GTF_SCHEMA),
                ],
            ));
        }
    }

    pub fn set_format(&mut self, id: &str, description: &str) {
        let record = IsomRecord::new("FORMAT", &[("ID", id), ("Description", description)]);
        self.upsert("ID", id, record);
    }

    /// keep only FORMAT records whose ID passes `keep`; records without ID are kept
    pub fn retain_formats(&mut self, mut keep: impl FnMut(&str) -> bool) {
        self.records
            .retain(|r| r.tag != "FORMAT" || r.get("ID").is_none_or(|id| keep(&id)));
    }

    /// true if a VERSION record carries the schema of this program and SAMPLE records exist;
    /// only merge writes SAMPLE records, other commands keep them from their input
    pub fn is_isomatch_merged(&self) -> bool {
        self.iter("VERSION")
            .any(|r| r.get("schema").as_deref() == Some(ISOM_GTF_SCHEMA))
            && self.iter("SAMPLE").next().is_some()
    }

    pub fn has_format(&self, id: &str) -> bool {
        self.iter("FORMAT")
            .any(|r| r.get("ID").as_deref() == Some(id))
    }

    /// file_id -> sample from SAMPLE records; errors on a missing, malformed or duplicated record
    pub fn samples(&self) -> Result<HashMap<u32, IsomSample>, HeaderError> {
        let mut samples = HashMap::new();
        for r in self.iter("SAMPLE") {
            let line = || format!("##ISOM <SAMPLE> {}", r.body);
            let id = r.get("id").ok_or_else(|| HeaderError::MissingSampleValue {
                key: "id".to_string(),
                line: line(),
            })?;
            let input = r
                .get("input")
                .ok_or_else(|| HeaderError::MissingSampleValue {
                    key: "input".to_string(),
                    line: line(),
                })?;
            let file_id = id
                .strip_prefix('S')
                .and_then(|n| n.parse::<u32>().ok())
                .filter(|&n| n > 0)
                .ok_or_else(|| HeaderError::InvalidSampleId { id: id.clone() })?;
            let file_name = PathBuf::from(&input)
                .file_name()
                .map(|name| name.to_string_lossy().to_string())
                .unwrap_or(input);
            if samples.insert(file_id, IsomSample { file_name }).is_some() {
                return Err(HeaderError::DuplicatedSampleId { id });
            }
        }
        if samples.is_empty() {
            return Err(HeaderError::NoSample);
        }
        Ok(samples)
    }

    /// append the current command line as `##ISOM <COMMAND> cmd=...`
    pub fn push_command(&mut self) {
        let command = std::env::args_os()
            .map(|arg| {
                arg.to_string_lossy()
                    .replace('\\', "\\\\")
                    .replace('"', "\\\"")
            })
            .collect::<Vec<_>>()
            .join(" ");
        self.push(IsomRecord {
            tag: "COMMAND".to_string(),
            body: format!("cmd={command}"),
        });
    }

    /// write non-ISOM lines, then ISOM records ordered by tag, keeping insertion order within a tag
    pub fn write(&self, writer: &mut dyn Write) -> io::Result<()> {
        for line in &self.others {
            writeln!(writer, "{line}")?;
        }
        let mut records: Vec<&IsomRecord> = self.records.iter().collect();
        records.sort_by_key(|r| r.rank());
        for r in records {
            writeln!(writer, "##ISOM <{}> {}", r.tag, r.body)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn written(header: &IsomHeader) -> Vec<String> {
        let mut out = Vec::new();
        header.write(&mut out).unwrap();
        String::from_utf8(out)
            .unwrap()
            .lines()
            .map(str::to_string)
            .collect()
    }

    #[test]
    fn reorders_and_keeps_raw_lines() {
        let mut header = IsomHeader::default();
        for line in [
            "##ISOM <VERSION> version=\"0.8.1\"; schema=\"1\"\n",
            "##ISOM <FORMAT> ID=\"A\"; Description=\"a\";",
            "##ISOM <COMMAND> cmd=isomatch merge x",
            "##gff-version 2",
            "##ISOM <FORMAT> ID=\"B\"; Description=\"b\";",
            "##ISOM <NEWTAG> k=\"v\";",
            "##ISOM <COMMAND> cmd=isomatch tools regroup-gene y",
        ] {
            header.add_line(line);
        }
        header.set_format("A", "a2");
        header.set_format("C", "c");

        assert_eq!(
            written(&header),
            [
                "##gff-version 2",
                "##ISOM <VERSION> version=\"0.8.1\"; schema=\"1\"",
                "##ISOM <FORMAT> ID=\"A\"; Description=\"a2\";",
                "##ISOM <FORMAT> ID=\"B\"; Description=\"b\";",
                "##ISOM <FORMAT> ID=\"C\"; Description=\"c\";",
                "##ISOM <NEWTAG> k=\"v\";",
                "##ISOM <COMMAND> cmd=isomatch merge x",
                "##ISOM <COMMAND> cmd=isomatch tools regroup-gene y",
            ]
        );
    }

    fn header_of(lines: &[&str]) -> IsomHeader {
        let mut header = IsomHeader::default();
        for line in lines {
            header.add_line(line);
        }
        header
    }

    #[test]
    fn validates_samples() {
        let ok = header_of(&[
            "##ISOM <VERSION> version=\"0.9.0\"; schema=\"1\"",
            "##ISOM <SAMPLE> id=\"S2\"; input=\"/data/b.gtf.gz\";",
            "##ISOM <SAMPLE> id=\"S1\"; input=\"a.gtf\";",
        ]);
        assert!(ok.is_isomatch_merged());
        let samples = ok.samples().unwrap();
        assert_eq!(samples[&1].file_name, "a.gtf");
        assert_eq!(samples[&2].file_name, "b.gtf.gz");

        let err = |lines: &[&str]| header_of(lines).samples().unwrap_err();
        assert!(matches!(err(&[]), HeaderError::NoSample));
        assert!(matches!(
            err(&["##ISOM <SAMPLE> id=\"S1\";"]),
            HeaderError::MissingSampleValue { .. }
        ));
        for bad in ["S0", "1", "Sx", "SS1"] {
            let line = format!("##ISOM <SAMPLE> id=\"{bad}\"; input=\"a\";");
            assert!(matches!(err(&[&line]), HeaderError::InvalidSampleId { .. }));
        }
        assert!(matches!(
            err(&[
                "##ISOM <SAMPLE> id=\"S1\"; input=\"a\";",
                "##ISOM <SAMPLE> id=\"S1\"; input=\"b\";",
            ]),
            HeaderError::DuplicatedSampleId { .. }
        ));
        assert!(!header_of(&["##ISOM <VERSION> schema=\"0\""]).is_isomatch_merged());
        // e.g. classify output of a plain GTF: VERSION without SAMPLE
        assert!(!header_of(&["##ISOM <VERSION> schema=\"1\""]).is_isomatch_merged());
    }

    #[test]
    fn retains_formats() {
        let mut header = header_of(&[
            "##ISOM <FORMAT> ID=\"ISOM_A\"; Description=\"a\";",
            "##ISOM <FORMAT> ID=\"keep_me\"; Description=\"b\";",
            "##ISOM <SAMPLE> id=\"S1\"; input=\"a\";",
        ]);
        assert!(header.has_format("ISOM_A"));
        header.retain_formats(|id| !id.starts_with("ISOM_"));
        assert_eq!(header.iter("FORMAT").count(), 1);
        assert!(!header.has_format("ISOM_A") && header.has_format("keep_me"));
        assert_eq!(header.iter("SAMPLE").count(), 1);
    }

    #[test]
    fn builds_records_and_version() {
        let mut header = IsomHeader::default();
        header.ensure_version();
        header.ensure_version();
        header.push(IsomRecord::new(
            "SAMPLE",
            &[("id", "S1"), ("input", "a\"b.gtf")],
        ));
        header.push_command();

        let lines = written(&header);
        assert_eq!(lines.len(), 3);
        assert!(lines[0].starts_with("##ISOM <VERSION> version=\""));
        assert!(lines[0].ends_with(&format!("schema=\"{ISOM_GTF_SCHEMA}\";")));
        assert_eq!(lines[1], "##ISOM <SAMPLE> id=\"S1\"; input=\"a\\\"b.gtf\";");
        assert!(lines[2].starts_with("##ISOM <COMMAND> cmd="));
        assert_eq!(
            header
                .iter("SAMPLE")
                .next()
                .unwrap()
                .get("input")
                .as_deref(),
            Some("a\"b.gtf")
        );
    }
}
