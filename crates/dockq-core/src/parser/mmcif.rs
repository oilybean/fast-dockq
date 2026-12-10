use rustc_hash::FxHashMap;

use crate::error::{DockQError, Result};
use crate::parser::ParseOptions;
use crate::structure::{RawChain, ResidueId, Structure};

#[derive(Debug, Clone, Copy)]
struct Token<'a> {
    text: &'a str,
    quoted: bool,
}

struct CifTokenizer<'a> {
    bytes: &'a [u8],
    src: &'a str,
    pos: usize,
}

impl<'a> CifTokenizer<'a> {
    fn new(src: &'a str) -> Self {
        Self {
            bytes: src.as_bytes(),
            src,
            pos: 0,
        }
    }

    fn next_token(&mut self) -> Option<Token<'a>> {
        let len = self.bytes.len();
        loop {
            // Skip ASCII whitespace
            while self.pos < len && self.bytes[self.pos].is_ascii_whitespace() {
                self.pos += 1;
            }
            if self.pos >= len {
                return None;
            }
            let b = self.bytes[self.pos];
            // Comment line
            if b == b'#' {
                while self.pos < len && self.bytes[self.pos] != b'\n' {
                    self.pos += 1;
                }
                continue;
            }
            // Semicolon multiline text field (only at start of line)
            if b == b';' && (self.pos == 0 || self.bytes[self.pos - 1] == b'\n') {
                self.pos += 1;
                let start = self.pos;
                while self.pos < len {
                    if self.bytes[self.pos] == b';' && self.bytes[self.pos - 1] == b'\n' {
                        let end = self.pos;
                        self.pos += 1;
                        return Some(Token {
                            text: &self.src[start..end],
                            quoted: true,
                        });
                    }
                    self.pos += 1;
                }
                return Some(Token {
                    text: &self.src[start..len],
                    quoted: true,
                });
            }
            // Single or double quoted string: closes on matching quote followed by whitespace or EOF
            if b == b'\'' || b == b'"' {
                let quote = b;
                self.pos += 1;
                let start = self.pos;
                while self.pos < len {
                    if self.bytes[self.pos] == quote
                        && (self.pos + 1 == len || self.bytes[self.pos + 1].is_ascii_whitespace())
                    {
                        let end = self.pos;
                        self.pos += 1;
                        return Some(Token {
                            text: &self.src[start..end],
                            quoted: true,
                        });
                    }
                    self.pos += 1;
                }
                return Some(Token {
                    text: &self.src[start..len],
                    quoted: true,
                });
            }
            // Unquoted token
            let start = self.pos;
            while self.pos < len && !self.bytes[self.pos].is_ascii_whitespace() {
                self.pos += 1;
            }
            return Some(Token {
                text: &self.src[start..self.pos],
                quoted: false,
            });
        }
    }
}

fn is_loop_terminator(tok: Token<'_>) -> bool {
    if tok.quoted {
        return false;
    }
    let t = tok.text;
    t.starts_with('_')
        || t.eq_ignore_ascii_case("loop_")
        || t.eq_ignore_ascii_case("stop_")
        || t.starts_with("data_")
        || t.starts_with("DATA_")
        || t.starts_with("save_")
        || t.starts_with("SAVE_")
}

#[derive(Default)]
struct AtomSiteCols {
    group_pdb: Option<usize>,
    label_atom_id: Option<usize>,
    label_comp_id: Option<usize>,
    type_symbol: Option<usize>,
    auth_asym_id: Option<usize>,
    label_asym_id: Option<usize>,
    cartn_x: Option<usize>,
    cartn_y: Option<usize>,
    cartn_z: Option<usize>,
    occupancy: Option<usize>,
    ins_code: Option<usize>,
    auth_seq_id: Option<usize>,
    label_seq_id: Option<usize>,
    model_num: Option<usize>,
}

fn next_tok<'a>(tok: &mut CifTokenizer<'a>, peeked: &mut Option<Token<'a>>) -> Option<Token<'a>> {
    if let Some(t) = peeked.take() {
        Some(t)
    } else {
        tok.next_token()
    }
}

pub fn parse_mmcif(content: &str, path: &str, opts: &ParseOptions<'_>) -> Result<Structure> {
    let mut tok = CifTokenizer::new(content);
    let mut peeked: Option<Token<'_>> = None;

    let mut chains: Vec<RawChain> = Vec::new();
    let mut chain_map: FxHashMap<String, usize> = FxHashMap::default();
    let mut found_atom_site = false;

    while let Some(t) = next_tok(&mut tok, &mut peeked) {
        if !t.quoted && t.text.eq_ignore_ascii_case("loop_") {
            // Read column headers
            let mut n_cols = 0usize;
            let mut is_atom_site = false;
            let mut cols = AtomSiteCols::default();

            while let Some(h) = next_tok(&mut tok, &mut peeked) {
                if !h.quoted && h.text.starts_with('_') {
                    if h.text.starts_with("_atom_site.") {
                        is_atom_site = true;
                        match h.text {
                            "_atom_site.group_PDB" => cols.group_pdb = Some(n_cols),
                            "_atom_site.label_atom_id" => cols.label_atom_id = Some(n_cols),
                            "_atom_site.label_comp_id" => cols.label_comp_id = Some(n_cols),
                            "_atom_site.type_symbol" => cols.type_symbol = Some(n_cols),
                            "_atom_site.auth_asym_id" => cols.auth_asym_id = Some(n_cols),
                            "_atom_site.label_asym_id" => cols.label_asym_id = Some(n_cols),
                            "_atom_site.Cartn_x" => cols.cartn_x = Some(n_cols),
                            "_atom_site.Cartn_y" => cols.cartn_y = Some(n_cols),
                            "_atom_site.Cartn_z" => cols.cartn_z = Some(n_cols),
                            "_atom_site.occupancy" => cols.occupancy = Some(n_cols),
                            "_atom_site.pdbx_PDB_ins_code" => cols.ins_code = Some(n_cols),
                            "_atom_site.auth_seq_id" => cols.auth_seq_id = Some(n_cols),
                            "_atom_site.label_seq_id" => cols.label_seq_id = Some(n_cols),
                            "_atom_site.pdbx_PDB_model_num" => cols.model_num = Some(n_cols),
                            _ => {}
                        }
                    }
                    n_cols += 1;
                } else {
                    peeked = Some(h);
                    break;
                }
            }

            if !is_atom_site || n_cols == 0 {
                // Skip tokens in non-_atom_site loop
                while let Some(v) = next_tok(&mut tok, &mut peeked) {
                    if is_loop_terminator(v) {
                        peeked = Some(v);
                        break;
                    }
                }
                continue;
            }

            found_atom_site = true;

            let col_group = cols.group_pdb.ok_or_else(|| DockQError::Parse {
                path: path.to_string(),
                message: "Missing _atom_site.group_PDB".to_string(),
            })?;
            let col_atom = cols.label_atom_id.ok_or_else(|| DockQError::Parse {
                path: path.to_string(),
                message: "Missing _atom_site.label_atom_id".to_string(),
            })?;
            let col_comp = cols.label_comp_id.ok_or_else(|| DockQError::Parse {
                path: path.to_string(),
                message: "Missing _atom_site.label_comp_id".to_string(),
            })?;
            let col_chain = if opts.auth_chains {
                cols.auth_asym_id.or(cols.label_asym_id)
            } else {
                cols.label_asym_id.or(cols.auth_asym_id)
            }
            .ok_or_else(|| DockQError::Parse {
                path: path.to_string(),
                message: "Missing _atom_site chain column".to_string(),
            })?;
            let col_x = cols.cartn_x.ok_or_else(|| DockQError::Parse {
                path: path.to_string(),
                message: "Missing _atom_site.Cartn_x".to_string(),
            })?;
            let col_y = cols.cartn_y.ok_or_else(|| DockQError::Parse {
                path: path.to_string(),
                message: "Missing _atom_site.Cartn_y".to_string(),
            })?;
            let col_z = cols.cartn_z.ok_or_else(|| DockQError::Parse {
                path: path.to_string(),
                message: "Missing _atom_site.Cartn_z".to_string(),
            })?;
            // DockQ MMCIFParser always sets auth_residues = True: auth_seq_id if present else label_seq_id
            let col_seq = cols
                .auth_seq_id
                .or(cols.label_seq_id)
                .ok_or_else(|| DockQError::Parse {
                    path: path.to_string(),
                    message: "Missing _atom_site sequence id column".to_string(),
                })?;

            let mut row: Vec<&str> = Vec::with_capacity(n_cols);
            let mut current_model_serial: Option<&str> = None;
            let mut current_model_idx: usize = 0;

            let mut current_chain_id: Option<String> = None;
            let mut current_chain_idx: usize = 0;
            let mut current_res_id: Option<ResidueId> = None;
            let mut current_res_name: Option<String> = None;
            let mut current_res_idx: usize = 0;

            'rows: loop {
                row.clear();
                for col_i in 0..n_cols {
                    match next_tok(&mut tok, &mut peeked) {
                        Some(v) => {
                            if col_i == 0 && is_loop_terminator(v) {
                                break 'rows;
                            }
                            row.push(v.text);
                        }
                        None => break 'rows,
                    }
                }
                if row.len() != n_cols {
                    break;
                }

                // Track model number switches (BioPython assigns model_id = 0, 1, 2... on distinct serials)
                if let Some(col_m) = cols.model_num {
                    let serial = row[col_m];
                    match current_model_serial {
                        None => {
                            current_model_serial = Some(serial);
                            current_model_idx = 0;
                        }
                        Some(prev) if prev != serial => {
                            current_model_serial = Some(serial);
                            current_model_idx += 1;
                            if current_model_idx > opts.model_number {
                                break 'rows;
                            }
                            current_chain_id = None;
                            current_res_id = None;
                            current_res_name = None;
                        }
                        _ => {}
                    }
                }
                if current_model_idx != opts.model_number {
                    continue;
                }

                let chain_id = row[col_chain];
                if let Some(allowed) = opts.chains {
                    if !allowed.iter().any(|c| c == chain_id) {
                        continue;
                    }
                }

                let group_pdb = row[col_group];
                let is_hetatm = group_pdb == "HETATM";
                if is_hetatm && !opts.parse_hetatms {
                    continue;
                }

                let elem_raw = cols.type_symbol.map(|c| row[c]).unwrap_or("");
                if elem_raw.eq_ignore_ascii_case("H") {
                    continue;
                }

                let seq_str = row[col_seq];
                if seq_str == "." || seq_str == "?" {
                    continue;
                }
                let resseq: i32 = match seq_str.parse() {
                    Ok(v) => v,
                    Err(_) => continue,
                };

                let icode = match cols.ins_code.map(|c| row[c]) {
                    Some(".") | Some("?") | Some("") | None => ' ',
                    Some(s) => s.chars().next().unwrap_or(' '),
                };

                let x: f32 = row[col_x].parse().map_err(|_| DockQError::Parse {
                    path: path.to_string(),
                    message: format!("Invalid Cartn_x '{}'", row[col_x]),
                })?;
                let y: f32 = row[col_y].parse().map_err(|_| DockQError::Parse {
                    path: path.to_string(),
                    message: format!("Invalid Cartn_y '{}'", row[col_y]),
                })?;
                let z: f32 = row[col_z].parse().map_err(|_| DockQError::Parse {
                    path: path.to_string(),
                    message: format!("Invalid Cartn_z '{}'", row[col_z]),
                })?;

                let occupancy = cols.occupancy.and_then(|c| row[c].parse::<f32>().ok());
                let resname = row[col_comp];
                let atom_name = row[col_atom];

                let res_id = ResidueId {
                    hetatm: is_hetatm,
                    resseq,
                    icode,
                };

                if current_chain_id.as_deref() != Some(chain_id) {
                    current_chain_idx = if let Some(&idx) = chain_map.get(chain_id) {
                        idx
                    } else {
                        let idx = chains.len();
                        chain_map.insert(chain_id.to_string(), idx);
                        chains.push(RawChain::new(chain_id.to_string()));
                        idx
                    };
                    current_chain_id = Some(chain_id.to_string());
                    current_res_id = None;
                    current_res_name = None;
                }

                if current_res_id != Some(res_id) || current_res_name.as_deref() != Some(resname) {
                    current_res_idx =
                        chains[current_chain_idx].get_or_insert_residue(res_id, resname);
                    current_res_id = Some(res_id);
                    current_res_name = Some(resname.to_string());
                }

                let elem_str = if is_hetatm {
                    elem_raw.to_ascii_uppercase()
                } else {
                    String::new()
                };

                chains[current_chain_idx].residues[current_res_idx].add_atom(
                    atom_name.to_string(),
                    elem_str,
                    [x, y, z],
                    occupancy,
                );
            }

            // Done parsing _atom_site
            break;
        }
    }

    if !found_atom_site {
        return Err(DockQError::Parse {
            path: path.to_string(),
            message: "No _atom_site loop found in mmCIF file".to_string(),
        });
    }

    let finalized = chains.into_iter().map(RawChain::finalize).collect();
    Ok(Structure::new(path.to_string(), finalized))
}
