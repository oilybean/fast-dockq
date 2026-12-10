use rustc_hash::FxHashMap;

use crate::error::{DockQError, Result};
use crate::parser::ParseOptions;
use crate::structure::{RawChain, ResidueId, Structure};

pub fn parse_pdb(content: &str, path: &str, opts: &ParseOptions<'_>) -> Result<Structure> {
    let mut chains: Vec<RawChain> = Vec::new();
    let mut chain_map: FxHashMap<String, usize> = FxHashMap::default();

    let mut current_model_idx: usize = 0;
    let mut model_open = false;
    let mut saw_target_model = false;

    let mut current_chain_id: Option<String> = None;
    let mut current_chain_idx: usize = 0;
    let mut current_res_id: Option<ResidueId> = None;
    let mut current_res_name: Option<String> = None;
    let mut current_res_idx: usize = 0;

    for (line_no, raw_line) in content.lines().enumerate() {
        let line = raw_line.trim_end_matches('\r');
        if line.len() < 6 {
            continue;
        }
        let record = &line.as_bytes()[0..6];

        match record {
            b"MODEL " => {
                if saw_target_model {
                    break;
                }
                model_open = true;
                current_chain_id = None;
                current_res_id = None;
                current_res_name = None;
                continue;
            }
            b"ENDMDL" => {
                if model_open && current_model_idx == opts.model_number {
                    break;
                }
                if model_open {
                    current_model_idx += 1;
                    model_open = false;
                }
                current_chain_id = None;
                current_res_id = None;
                current_res_name = None;
                continue;
            }
            b"END   " | b"CONECT" => {
                break;
            }
            b"ATOM  " | b"HETATM" => {}
            _ => continue,
        }

        let is_hetatm = record == b"HETATM";
        if is_hetatm && !opts.parse_hetatms {
            continue;
        }

        if !model_open {
            model_open = true;
        }
        if current_model_idx != opts.model_number {
            continue;
        }
        saw_target_model = true;

        let bytes = line.as_bytes();
        if bytes.len() < 54 {
            return Err(DockQError::Parse {
                path: path.to_string(),
                message: format!("Truncated PDB coordinate line at line {}", line_no + 1),
            });
        }

        let chain_ch = bytes[21] as char;
        let chain_id_str = chain_ch.to_string();
        if let Some(allowed) = opts.chains {
            if !allowed.iter().any(|c| c == &chain_id_str) {
                continue;
            }
        }

        // Element check: columns 77-78 (0-based 76..78)
        let elem = if bytes.len() > 76 {
            let end = bytes.len().min(78);
            line[76..end].trim()
        } else {
            ""
        };
        if elem.eq_ignore_ascii_case("H") {
            continue;
        }

        // Atom name: columns 13-16 (0-based 12..16)
        let fullname = &line[12..16];
        let mut parts = fullname.split_ascii_whitespace();
        let name = match (parts.next(), parts.next()) {
            (Some(single), None) => single,
            _ => fullname,
        };

        let resname = line[17..20].trim();
        let resseq: i32 = line[22..26]
            .split_ascii_whitespace()
            .next()
            .and_then(|s| s.parse().ok())
            .ok_or_else(|| DockQError::Parse {
                path: path.to_string(),
                message: format!("Invalid residue sequence number at line {}", line_no + 1),
            })?;
        let icode = bytes[26] as char;
        let res_id = ResidueId {
            hetatm: is_hetatm,
            resseq,
            icode,
        };

        let x: f32 = line[30..38].trim().parse().map_err(|_| DockQError::Parse {
            path: path.to_string(),
            message: format!("Invalid X coordinate at line {}", line_no + 1),
        })?;
        let y: f32 = line[38..46].trim().parse().map_err(|_| DockQError::Parse {
            path: path.to_string(),
            message: format!("Invalid Y coordinate at line {}", line_no + 1),
        })?;
        let z: f32 = line[46..54].trim().parse().map_err(|_| DockQError::Parse {
            path: path.to_string(),
            message: format!("Invalid Z coordinate at line {}", line_no + 1),
        })?;

        let occupancy = if bytes.len() >= 60 {
            line[54..60].trim().parse::<f32>().ok()
        } else {
            None
        };

        let chain_changed = current_chain_id.as_deref() != Some(chain_id_str.as_str());
        if chain_changed {
            current_chain_idx = if let Some(&idx) = chain_map.get(&chain_id_str) {
                idx
            } else {
                let idx = chains.len();
                chain_map.insert(chain_id_str.clone(), idx);
                chains.push(RawChain::new(chain_id_str.clone()));
                idx
            };
            current_chain_id = Some(chain_id_str);
            current_res_id = None;
            current_res_name = None;
        }

        let res_changed =
            current_res_id != Some(res_id) || current_res_name.as_deref() != Some(resname);
        if res_changed {
            current_res_idx = chains[current_chain_idx].get_or_insert_residue(res_id, resname);
            current_res_id = Some(res_id);
            current_res_name = Some(resname.to_string());
        }

        let elem_str = if !elem.is_empty() {
            elem.to_ascii_uppercase()
        } else if is_hetatm {
            // Fallback for PDB HETATM lines missing columns 77-78: infer from atom name prefix
            name.chars()
                .take_while(|c| c.is_ascii_alphabetic())
                .collect::<String>()
                .to_ascii_uppercase()
        } else {
            String::new()
        };

        chains[current_chain_idx].residues[current_res_idx].add_atom(
            name.to_string(),
            elem_str,
            [x, y, z],
            occupancy,
        );
    }

    let finalized = chains.into_iter().map(RawChain::finalize).collect();
    Ok(Structure::new(path.to_string(), finalized))
}
