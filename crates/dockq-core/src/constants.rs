pub const FNAT_THRESHOLD: f32 = 5.0;
pub const FNAT_THRESHOLD_PEPTIDE: f32 = 4.0;
pub const INTERFACE_THRESHOLD: f32 = 10.0;
pub const INTERFACE_THRESHOLD_PEPTIDE: f32 = 8.0;
pub const CLASH_THRESHOLD: f32 = 2.0;
pub const BOND_TOLERANCE: f32 = 0.4;

/// Covalent radii (Å) from Cordero et al. (2008), matching `DockQ/constants.py`.
pub fn covalent_radius(element: &str) -> f32 {
    match element.trim().to_ascii_uppercase().as_str() {
        "H" => 0.31,
        "HE" => 0.28,
        "LI" => 1.28,
        "BE" => 0.96,
        "B" => 0.84,
        "C" => 0.76,
        "N" => 0.71,
        "O" => 0.66,
        "F" => 0.57,
        "NE" => 0.58,
        "NA" => 1.66,
        "MG" => 1.41,
        "AL" => 1.21,
        "SI" => 1.11,
        "P" => 1.07,
        "S" => 1.05,
        "CL" => 1.02,
        "AR" => 1.06,
        "K" => 2.03,
        "CA" => 1.76,
        "SC" => 1.7,
        "TI" => 1.6,
        "V" => 1.53,
        "CR" => 1.39,
        "MN" => 1.5,
        "FE" => 1.42,
        "CO" => 1.38,
        "NI" => 1.24,
        "CU" => 1.32,
        "ZN" => 1.22,
        "GA" => 1.22,
        "GE" => 1.2,
        "AS" => 1.19,
        "SE" => 1.2,
        "BR" => 1.2,
        "KR" => 1.16,
        "RB" => 2.2,
        "SR" => 1.95,
        "Y" => 1.9,
        "ZR" => 1.75,
        "NB" => 1.64,
        "MO" => 1.54,
        "TC" => 1.47,
        "RU" => 1.46,
        "RH" => 1.42,
        "PD" => 1.39,
        "AG" => 1.45,
        "CD" => 1.44,
        "IN" => 1.42,
        "SN" => 1.39,
        "SB" => 1.39,
        "TE" => 1.38,
        "I" => 1.39,
        "XE" => 1.4,
        "CS" => 2.44,
        "BA" => 2.15,
        "LA" => 2.07,
        "CE" => 2.04,
        "PR" => 2.03,
        "ND" => 2.01,
        "PM" => 1.99,
        "SM" => 1.98,
        "EU" => 1.98,
        "GD" => 1.96,
        "TB" => 1.94,
        "DY" => 1.92,
        "HO" => 1.92,
        "ER" => 1.89,
        "TM" => 1.9,
        "YB" => 1.87,
        "LU" => 1.87,
        "HF" => 1.75,
        "TA" => 1.7,
        "W" => 1.62,
        "RE" => 1.51,
        "OS" => 1.44,
        "IR" => 1.41,
        "PT" => 1.36,
        "AU" => 1.36,
        "HG" => 1.32,
        "TL" => 1.45,
        "PB" => 1.46,
        "BI" => 1.48,
        "PO" => 1.4,
        "AT" => 1.5,
        "RN" => 1.5,
        "FR" => 2.6,
        "RA" => 2.21,
        "AC" => 2.15,
        "TH" => 2.06,
        "PA" => 2.0,
        "U" => 1.96,
        "NP" => 1.9,
        "PU" => 1.87,
        "AM" => 1.8,
        "CM" => 1.69,
        _ => 2.0,
    }
}

pub const BACKBONE_ATOMS: [&str; 16] = [
    "CA", "C", "N", "O", "P", "OP1", "OP2", "O2'", "O3'", "O4'", "O5'", "C1'", "C2'", "C3'", "C4'",
    "C5'",
];

#[inline]
pub fn backbone_atom_index(name: &str) -> Option<u8> {
    BACKBONE_ATOMS
        .iter()
        .position(|&a| a == name)
        .map(|i| i as u8)
}

/// Converts a 3-letter amino acid code to its 1-letter code, matching BioPython's
/// `seq1(resname, custom_map={"MSE": "M", "CME": "C"})` with `protein_letters_3to1_extended`.
pub fn aa3_to_1(resname: &str) -> char {
    let bytes = resname.as_bytes();
    if bytes.len() != 3 {
        return 'X';
    }
    let upper = [
        bytes[0].to_ascii_uppercase(),
        bytes[1].to_ascii_uppercase(),
        bytes[2].to_ascii_uppercase(),
    ];
    match &upper {
        b"ALA" => 'A',
        b"CYS" => 'C',
        b"ASP" => 'D',
        b"GLU" => 'E',
        b"PHE" => 'F',
        b"GLY" => 'G',
        b"HIS" => 'H',
        b"ILE" => 'I',
        b"LYS" => 'K',
        b"LEU" => 'L',
        b"MET" => 'M',
        b"ASN" => 'N',
        b"PRO" => 'P',
        b"GLN" => 'Q',
        b"ARG" => 'R',
        b"SER" => 'S',
        b"THR" => 'T',
        b"VAL" => 'V',
        b"TRP" => 'W',
        b"TYR" => 'Y',
        // Extended BioPython table
        b"ASX" => 'B',
        b"XAA" => 'X',
        b"GLX" => 'Z',
        b"XLE" => 'J',
        b"SEC" => 'U',
        b"PYL" => 'O',
        // DockQ custom_map
        b"MSE" => 'M',
        b"CME" => 'C',
        _ => 'X',
    }
}

/// Converts a residue name to its sequence character(s) following DockQ's `parsers.py`.
pub fn resname_to_seq_piece(resname: &str, out: &mut String) {
    match resname.len() {
        3 => out.push(aa3_to_1(resname)),
        2 => {
            if let Some(ch) = resname.chars().last() {
                out.push(ch);
            }
        }
        _ => out.push_str(resname),
    }
}
