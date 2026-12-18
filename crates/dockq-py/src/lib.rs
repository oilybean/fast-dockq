// pyo3 0.23 generates a module named after each #[pyfunction], including `load_PDB`.
#![allow(non_snake_case)]

use dockq_core::batch::{
    score_one_vs_many as core_one_vs_many, score_pairs as core_pairs, BatchOutcome,
};
use dockq_core::chainmap::{run_dockq, DockQConfig, DockQReport, ParsedMapping, SearchMode};
use dockq_core::evaluate_files;
use dockq_core::parser::{load_structure, ParseOptions};
use dockq_core::scoring::InterfaceResult;
use dockq_core::structure::Structure;
use numpy::{PyArray1, PyArrayMethods, PyReadonlyArrayDyn, ToPyArray};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

pyo3::create_exception!(_core, NoNativeInterfaces, PyRuntimeError);

fn parse_search_mode(s: &str) -> PyResult<SearchMode> {
    match s.to_ascii_lowercase().as_str() {
        "exhaustive" => Ok(SearchMode::Exhaustive),
        "bnb" | "branch_and_bound" | "branch-and-bound" => Ok(SearchMode::BranchAndBound),
        other => Err(PyValueError::new_err(format!(
            "Invalid search mode '{other}': expected 'exhaustive' or 'bnb'"
        ))),
    }
}

fn interface_to_pydict<'py>(py: Python<'py>, r: &InterfaceResult) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("DockQ", r.dockq)?;
    d.set_item("LRMSD", r.lrmsd)?;
    d.set_item("chain1", &r.model_chain1)?;
    d.set_item("chain2", &r.model_chain2)?;
    d.set_item("native_chain1", &r.native_chain1)?;
    d.set_item("native_chain2", &r.native_chain2)?;
    if let Some(ref het) = r.is_het {
        d.set_item("is_het", het)?;
        let mapping = PyDict::new(py);
        for (model, native) in r.atom_mapping.iter().enumerate() {
            mapping.set_item(model, native)?;
        }
        d.set_item("mapping", mapping)?;
    } else {
        d.set_item("is_het", false)?;
        d.set_item("F1", r.f1)?;
        d.set_item("iRMSD", r.irmsd)?;
        d.set_item("fnat", r.fnat)?;
        d.set_item("nat_correct", r.nat_correct)?;
        d.set_item("nat_total", r.nat_total)?;
        d.set_item("fnonnat", r.fnonnat)?;
        d.set_item("nonnat_count", r.nonnat_count)?;
        d.set_item("model_total", r.model_total)?;
        d.set_item("clashes", r.clashes)?;
        d.set_item("len1", r.len1)?;
        d.set_item("len2", r.len2)?;
        d.set_item("class1", r.class1)?;
        d.set_item("class2", r.class2)?;
    }
    Ok(d)
}

fn report_to_pydict<'py>(py: Python<'py>, report: &DockQReport) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("model", &report.model)?;
    d.set_item("native", &report.native)?;
    d.set_item("best_dockq", report.best_dockq)?;
    d.set_item("GlobalDockQ", report.global_dockq)?;
    d.set_item("GlobalDockQ_UB", report.global_dockq_ub)?;
    d.set_item("exact", report.exact)?;
    d.set_item("certified_capri_class", report.certified_capri_class)?;
    d.set_item("best_mapping_str", &report.best_mapping_str)?;
    d.set_item("num_combinations", report.num_combinations)?;

    let mapping_dict = PyDict::new(py);
    for (nat, mod_id) in &report.best_mapping {
        mapping_dict.set_item(nat, mod_id)?;
    }
    d.set_item("best_mapping", mapping_dict)?;

    let best_result = PyDict::new(py);
    let ifaces_list = PyList::empty(py);
    for r in &report.interfaces {
        let rd = interface_to_pydict(py, r)?;
        let key = format!("{}{}", r.native_chain1, r.native_chain2);
        best_result.set_item(key, &rd)?;
        ifaces_list.append(rd)?;
    }
    d.set_item("best_result", best_result)?;
    d.set_item("interfaces", ifaces_list)?;
    Ok(d)
}

fn outcome_to_pydict<'py>(py: Python<'py>, o: &BatchOutcome) -> PyResult<Bound<'py, PyDict>> {
    let d = PyDict::new(py);
    d.set_item("model", &o.model)?;
    d.set_item("native", &o.native)?;
    d.set_item("ok", o.ok)?;
    if let Some(ref rep) = o.report {
        d.set_item("result", report_to_pydict(py, rep)?)?;
    } else if let Some(ref err) = o.error {
        d.set_item("error", err)?;
    }
    Ok(d)
}

#[pyclass(name = "Structure")]
pub struct PyStructure {
    inner: Structure,
}

#[pymethods]
impl PyStructure {
    #[getter]
    fn path(&self) -> &str {
        &self.inner.path
    }

    #[getter]
    fn chain_ids(&self) -> Vec<String> {
        self.inner.chain_ids()
    }

    fn __len__(&self) -> usize {
        self.inner.chains.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "Structure(path='{}', chains={:?})",
            self.inner.path,
            self.inner.chain_ids()
        )
    }
}

/// Ligand scoring compiled once per reference, then run over many poses.
///
/// `reference` is the reference coordinates, one `(x, y, z)` per atom; every index given
/// to `add_ligand` and every pose scored is in that atom order. Poses are read through the
/// buffer protocol, so a C-contiguous float32 array of shape `[n_poses, n_atoms, 3]` is
/// scored without being copied.
#[pyclass]
struct LigandScorer {
    target: dockq_core::ligand_metrics::ScoringTarget,
    /// Set by `set_chains`, which is what turns the chain permutation from something the
    /// caller fixes into something the scorer solves.
    joint: Option<(dockq_core::joint::JointTarget, Vec<Vec<usize>>)>,
}

#[pymethods]
impl LigandScorer {
    #[new]
    fn new(reference: Vec<[f32; 3]>) -> Self {
        Self {
            target: dockq_core::ligand_metrics::ScoringTarget::new(reference),
            joint: None,
        }
    }

    /// Registers one ligand.
    ///
    /// `atoms`, `site` and `anchors` index the reference. `autos` is the flattened
    /// `[n_auto, len(atoms)]` table of automorphisms and must contain the identity;
    /// `ligand_automorphisms` produces it. Ligands sharing a `class_id` are copies of one
    /// molecule and may be exchanged. `iterative` turns on peppr's outlier removal during
    /// the binding-site superposition.
    #[pyo3(signature = (atoms, site, anchors, iterative, autos, class_id,
                        lddt_defined, rmsd_defined))]
    #[allow(clippy::too_many_arguments)]
    fn add_ligand(
        &mut self,
        atoms: Vec<u32>,
        site: Vec<u32>,
        anchors: Vec<u32>,
        iterative: bool,
        autos: Vec<u32>,
        class_id: usize,
        lddt_defined: bool,
        rmsd_defined: bool,
    ) -> PyResult<()> {
        self.target
            .add_ligand(
                atoms,
                site,
                anchors,
                iterative,
                autos,
                class_id,
                lddt_defined,
                rmsd_defined,
            )
            .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))
    }

    #[getter]
    fn n_atoms(&self) -> usize {
        self.target.n_atoms()
    }

    #[getter]
    fn n_ligands(&self) -> usize {
        self.target.n_ligands()
    }

    /// Scores every pose in `coords`, a C-contiguous float32 array of shape
    /// `[..., n_atoms, 3]`, read in place. Returns `(lddt_pli, bisy_rmsd)`, flat arrays
    /// with one entry per pose.
    ///
    /// With `symmetry` both metrics are optimised exactly over each ligand's automorphisms
    /// and over the assignment of interchangeable copies. Polymer chains are taken as
    /// given: the reference atom order IS the chain correspondence. A metric that is
    /// undefined for a pose comes back as NaN.
    ///
    /// That fixed correspondence is the wrong one whenever a predictor puts a ligand on
    /// the twin of the chain that holds it in the reference -- a homodimer then scores
    /// against an empty site, lDDT-PLI 0 where the answer is 0.96. If `set_chains` has
    /// named chains that may be exchanged, this warns, and `solve` is what you want.
    #[pyo3(signature = (coords, symmetry=true, threads=1))]
    #[allow(clippy::type_complexity)]
    fn score<'py>(
        &self,
        py: Python<'py>,
        coords: PyReadonlyArrayDyn<'py, f32>,
        symmetry: bool,
        threads: usize,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        if let Some((_, groups)) = &self.joint {
            if groups.iter().any(|g| g.len() > 1) {
                pyo3::PyErr::warn(
                    py,
                    &py.get_type::<pyo3::exceptions::PyUserWarning>(),
                    c"chains were set as interchangeable, but score() holds them at the reference order; call solve() for the joint optimum",
                    1,
                )?;
            }
        }
        let view = coords.as_array();
        let values = view
            .as_slice()
            .ok_or_else(|| pyo3::exceptions::PyTypeError::new_err("coords must be C-contiguous"))?;
        let (lddt, rmsd) = py
            .allow_threads(|| self.target.score_many(values, symmetry, threads))
            .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
        Ok((lddt.to_pyarray(py), rmsd.to_pyarray(py)))
    }

    /// Builds a scorer straight from a reference structure file.
    ///
    /// Everything the ligand metrics need -- which atoms are a ligand, its binding site,
    /// its superposition anchors, which ligands are copies of one molecule, and their
    /// automorphisms -- is derived from the file. The chain groups are set too, so
    /// `solve` works without a further call. No Python chemistry library is involved.
    ///
    /// `auth_chains` defaults to false, unlike the rest of fast-dockq: the author column
    /// names a protein and the ligands sitting in it alike, which leaves them in one
    /// chain that is neither, and compiling it is refused rather than guessed at.
    ///
    /// Returns `(scorer, info)`. `info` carries `coords`, the reference in the order the
    /// scorer reads a pose, along with `chain_ids`, `chain_sequences`, `chain_of`,
    /// `groups` and `ligands`.
    #[staticmethod]
    #[pyo3(signature = (path, site_cutoff=4.0, min_anchor_residues=3,
                        drop_solvent=true, drop_monoatomic=true, auth_chains=false))]
    #[allow(clippy::too_many_arguments)]
    fn from_file<'py>(
        py: Python<'py>,
        path: &str,
        site_cutoff: f32,
        min_anchor_residues: usize,
        drop_solvent: bool,
        drop_monoatomic: bool,
        auth_chains: bool,
    ) -> PyResult<(Self, Bound<'py, PyDict>)> {
        use dockq_core::ligand_compile::{compile_ligand_target, CompileOptions};

        let mut options = ParseOptions::new();
        // Without this the parser keeps no ligand at all.
        options.parse_hetatms = true;
        // Which column names the chains; biotite's `use_author_fields` is the same
        // choice. It defaults the other way here than elsewhere in fast-dockq, because
        // the author column gives a protein and the ligands sitting in it one name, and
        // then neither can be scored.
        options.auth_chains = auth_chains;
        let structure = load_structure(path, &options)
            .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
        let compiled = compile_ligand_target(
            &structure,
            &CompileOptions {
                site_cutoff,
                min_anchor_residues,
                drop_solvent,
                drop_monoatomic,
            },
        )
        .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;

        let groups = compiled.sequence_groups();
        let joint =
            dockq_core::joint::JointTarget::compile(&compiled.target, &compiled.chain_of, &groups)
                .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;

        let info = PyDict::new(py);
        let coords: Vec<f32> = compiled.coords.iter().flatten().copied().collect();
        info.set_item(
            "coords",
            coords.to_pyarray(py).reshape([compiled.coords.len(), 3])?,
        )?;
        info.set_item("chain_ids", compiled.chain_ids)?;
        info.set_item("chain_sequences", compiled.chain_sequences)?;
        info.set_item("chain_of", compiled.chain_of.clone())?;
        info.set_item("groups", groups.clone())?;
        info.set_item("ligands", compiled.ligands)?;
        Ok((
            Self {
                target: compiled.target,
                joint: Some((joint, groups)),
            },
            info,
        ))
    }

    /// Tells the scorer which polymer chain owns each reference atom, and which chains
    /// are interchangeable, so that `solve` can choose the chain correspondence instead
    /// of taking it from the atom order.
    ///
    /// `chain_of` has one entry per reference atom: the chain's index, or
    /// `4294967295` for an atom in no polymer chain. `groups` lists the sets of chain
    /// indices whose members may be exchanged; a chain in no group is fixed. Call it
    /// after every ligand is registered.
    fn set_chains(&mut self, chain_of: Vec<u32>, groups: Vec<Vec<usize>>) -> PyResult<()> {
        let joint = dockq_core::joint::JointTarget::compile(&self.target, &chain_of, &groups)
            .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;
        self.joint = Some((joint, groups));
        Ok(())
    }

    /// What ligand `k` was compiled into: its atoms, binding site, anchors, whether the
    /// superposition removes outliers, how many automorphisms it has and which class of
    /// interchangeable copies it belongs to.
    ///
    /// This is here so that two compilers can be held against each other field by field,
    /// not only through the scores they lead to.
    fn ligand<'py>(&self, py: Python<'py>, k: usize) -> PyResult<Bound<'py, PyDict>> {
        if k >= self.target.n_ligands() {
            return Err(pyo3::exceptions::PyIndexError::new_err(
                "ligand index out of range",
            ));
        }
        let out = PyDict::new(py);
        out.set_item("atoms", self.target.ligand_atoms(k))?;
        out.set_item("site", self.target.ligand_site(k))?;
        out.set_item("anchors", self.target.ligand_anchors(k))?;
        out.set_item("iterative", self.target.ligand_is_iterative(k))?;
        out.set_item("n_automorphisms", self.target.ligand_n_automorphisms(k))?;
        out.set_item("class_id", self.target.ligand_class(k))?;
        Ok(out)
    }

    /// What building the table for one pose costs, without searching it.
    ///
    /// Returns `(cells, seconds)`. The search and the table are the two halves of a
    /// solve, and they grow differently -- the table with the support sizes and the
    /// number of copies, the search with the chain count -- so a slow solve is only
    /// diagnosable if they can be told apart.
    fn tabulate_cost(
        &self,
        py: Python<'_>,
        coords: PyReadonlyArrayDyn<'_, f32>,
    ) -> PyResult<(usize, f64)> {
        let (joint, _) = self.joint.as_ref().ok_or_else(joint_missing)?;
        let view = coords.as_array();
        let values = view
            .as_slice()
            .ok_or_else(|| pyo3::exceptions::PyTypeError::new_err("coords must be C-contiguous"))?;
        let stride = self.target.n_atoms() * 3;
        Ok(py.allow_threads(|| {
            let start = std::time::Instant::now();
            let table = joint.tabulate(&self.target, &values[..stride]);
            (table.n_cells(), start.elapsed().as_secs_f64())
        }))
    }

    /// The chains ligand `k`'s score reads. Nothing outside them can change it.
    fn support(&self, k: usize) -> PyResult<Vec<usize>> {
        let (joint, _) = self.joint.as_ref().ok_or_else(joint_missing)?;
        Ok(joint.support(k).to_vec())
    }

    /// Scores every pose in `coords` over the chain permutation as well, by
    /// branch-and-bound against the ligand term.
    ///
    /// The two metrics are optimised separately, as they are within a pose, so each comes
    /// with the permutation that achieves it. Returns
    /// `(lddt_pli, bisy_rmsd, lddt_perm, rmsd_perm, bounds, exact)`, where `bounds`
    /// counts the relaxations the search evaluated -- what it cost, against the `C!`
    /// scorings it stands in for -- and `exact` says the tree was exhausted, so the
    /// answer is a proved optimum. With `time_limit` set, a search that runs out returns
    /// its best permutation so far and `exact` false; the certified ceiling above it is
    /// then what bounds the error.
    #[pyo3(signature = (coords, threads=1, time_limit=None))]
    #[allow(clippy::type_complexity)]
    fn solve<'py>(
        &self,
        py: Python<'py>,
        coords: PyReadonlyArrayDyn<'py, f32>,
        threads: usize,
        time_limit: Option<f64>,
    ) -> PyResult<(
        Bound<'py, PyArray1<f64>>,
        Bound<'py, PyArray1<f64>>,
        Vec<Vec<usize>>,
        Vec<Vec<usize>>,
        u64,
        bool,
    )> {
        use dockq_core::joint::{JointProblem, Objective};

        let (joint, groups) = self.joint.as_ref().ok_or_else(joint_missing)?;
        let view = coords.as_array();
        let values = view
            .as_slice()
            .ok_or_else(|| pyo3::exceptions::PyTypeError::new_err("coords must be C-contiguous"))?;
        let stride = self.target.n_atoms() * 3;
        if stride == 0 || values.len() % stride != 0 {
            return Err(pyo3::exceptions::PyValueError::new_err(
                "coords is not a whole number of poses",
            ));
        }

        let solve_one = |xyz: &[f32]| {
            let table = joint.tabulate(&self.target, xyz);
            // No DockQ edges: this path solves the ligand side against the chain
            // permutation. The caller supplies interfaces through `dockq_core` when it
            // wants the whole objective.
            let problem = JointProblem {
                target: joint,
                table: &table,
                objective: Objective::LddtPli,
                lambda: 1.0,
                edges: &[],
                flat: &[],
            };
            let other = JointProblem {
                objective: Objective::NegRmsd,
                ..problem
            };
            match time_limit {
                // Each metric gets the whole budget: they are separate searches.
                Some(seconds) => (
                    problem.solve_within(groups, seconds),
                    other.solve_within(groups, seconds),
                ),
                None => (problem.solve(groups), other.solve(groups)),
            }
        };

        let solved: Vec<_> = py.allow_threads(|| {
            let poses: Vec<&[f32]> = values.chunks_exact(stride).collect();
            if threads <= 1 {
                poses.iter().map(|xyz| solve_one(xyz)).collect()
            } else {
                use rayon::prelude::*;
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .expect("thread pool");
                pool.install(|| poses.par_iter().map(|xyz| solve_one(xyz)).collect())
            }
        });

        let mut lddt = Vec::with_capacity(solved.len());
        let mut rmsd = Vec::with_capacity(solved.len());
        let mut lddt_perm = Vec::with_capacity(solved.len());
        let mut rmsd_perm = Vec::with_capacity(solved.len());
        let mut bounds = 0u64;
        let mut exact = true;
        for (l, r) in solved {
            lddt.push(l.ligand);
            rmsd.push(-r.ligand);
            bounds += l.bounds + r.bounds;
            exact &= l.exact && r.exact;
            lddt_perm.push(l.perm);
            rmsd_perm.push(r.perm);
        }
        Ok((
            lddt.to_pyarray(py),
            rmsd.to_pyarray(py),
            lddt_perm,
            rmsd_perm,
            bounds,
            exact,
        ))
    }
}

fn joint_missing() -> PyErr {
    pyo3::exceptions::PyRuntimeError::new_err(
        "call set_chains before solving for the chain permutation",
    )
}

/// Every element-aware automorphism of one small molecule.
///
/// `coords` are the atom coordinates and `elements` their element symbols, in one order.
/// Returns `(permutations, truncated)`: each permutation sends atom `i` to `perm[i]`, the
/// identity comes first, and `truncated` says the search hit its cap and the list is a
/// subset. Bonds are taken from the geometry, as DockQ takes them.
///
/// This is the correspondence OpenStructure and peppr use for ligand metrics, which labels
/// atoms by element. It is not the one DockQ uses for its symmetry-corrected ligand RMSD:
/// that one ignores elements, and `score(..., small_molecule=True)` keeps following it.
#[pyfunction]
fn ligand_automorphisms(
    coords: Vec<[f64; 3]>,
    elements: Vec<String>,
) -> PyResult<(Vec<Vec<u32>>, bool)> {
    if coords.len() != elements.len() {
        return Err(pyo3::exceptions::PyValueError::new_err(
            "coords and elements must have the same length",
        ));
    }
    let graph = dockq_core::ligand::MoleculeGraph::new(&coords, &elements);
    Ok(graph.automorphisms())
}

/// Loads a PDB or mmCIF (plain or `.gz`) structure, mirroring `DockQ.DockQ.load_PDB`.
#[pyfunction]
#[allow(non_snake_case)]
#[pyo3(signature = (path, chains=None, small_molecule=false, n_model=0))]
fn load_PDB(
    py: Python<'_>,
    path: String,
    chains: Option<Vec<String>>,
    small_molecule: bool,
    n_model: usize,
) -> PyResult<PyStructure> {
    let res = py.allow_threads(|| {
        let opts = ParseOptions {
            chains: chains.as_deref(),
            parse_hetatms: small_molecule,
            auth_chains: !small_molecule,
            model_number: n_model,
        };
        load_structure(&path, &opts)
    });
    match res {
        Ok(inner) => Ok(PyStructure { inner }),
        Err(e) => Err(PyRuntimeError::new_err(e.to_string())),
    }
}

/// Evaluates DockQ on pre-loaded structures with an explicit `chain_map` (`native -> model`),
/// mirroring `DockQ.DockQ.run_on_all_native_interfaces`.
#[pyfunction]
#[pyo3(signature = (model, native, chain_map=None, no_align=false, capri_peptide=false, small_molecule=false))]
fn run_on_all_native_interfaces<'py>(
    py: Python<'py>,
    model: &PyStructure,
    native: &PyStructure,
    chain_map: Option<&Bound<'py, PyDict>>,
    no_align: bool,
    capri_peptide: bool,
    small_molecule: bool,
) -> PyResult<(Bound<'py, PyDict>, f64)> {
    let parsed_mapping = if let Some(cm) = chain_map {
        let mut init = Vec::with_capacity(cm.len());
        let mut mod_filter = Vec::with_capacity(cm.len());
        let mut nat_filter = Vec::with_capacity(cm.len());
        for (k, v) in cm.iter() {
            let nat_id: String = k.extract()?;
            let mod_id: String = v.extract()?;
            nat_filter.push(nat_id.clone());
            mod_filter.push(mod_id.clone());
            init.push((nat_id, mod_id));
        }
        ParsedMapping {
            initial_mapping: init,
            model_chains_filter: Some(mod_filter),
            native_chains_filter: Some(nat_filter),
        }
    } else {
        ParsedMapping {
            initial_mapping: Vec::new(),
            model_chains_filter: None,
            native_chains_filter: None,
        }
    };

    let config = DockQConfig {
        no_align,
        capri_peptide,
        small_molecule,
        ..Default::default()
    };

    let report = py
        .allow_threads(|| run_dockq(&model.inner, &native.inner, &parsed_mapping, &config))
        .map_err(|e| match e {
            dockq_core::error::DockQError::NoNativeInterfaces => {
                NoNativeInterfaces::new_err(e.to_string())
            }
            _ => PyRuntimeError::new_err(e.to_string()),
        })?;

    let result_dict = PyDict::new(py);
    for r in &report.interfaces {
        let key = (r.native_chain1.clone(), r.native_chain2.clone());
        result_dict.set_item(key, interface_to_pydict(py, r)?)?;
    }
    Ok((result_dict, report.best_dockq))
}

/// Evaluates a single `(model_path, native_path)` pair and returns a DockQ result dictionary.
#[pyfunction]
#[pyo3(signature = (
    model_path,
    native_path,
    *,
    mapping=None,
    no_align=false,
    capri_peptide=false,
    small_molecule=false,
    allowed_mismatches=0,
    n_cpu=None,
    search="bnb",
    time_limit=None,
    certify_capri=false,
    float32_compat=false
))]
#[allow(clippy::too_many_arguments)]
fn score<'py>(
    py: Python<'py>,
    model_path: String,
    native_path: String,
    mapping: Option<String>,
    no_align: bool,
    capri_peptide: bool,
    small_molecule: bool,
    allowed_mismatches: usize,
    n_cpu: Option<usize>,
    search: &str,
    time_limit: Option<f64>,
    certify_capri: bool,
    float32_compat: bool,
) -> PyResult<Bound<'py, PyDict>> {
    let config = DockQConfig {
        no_align,
        capri_peptide,
        small_molecule,
        allowed_mismatches,
        mapping,
        n_threads: n_cpu,
        search: parse_search_mode(search)?,
        time_limit_secs: time_limit,
        certify_capri,
        float32_compat,
    };
    let report = py
        .allow_threads(|| evaluate_files(&model_path, &native_path, &config))
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;
    report_to_pydict(py, &report)
}

/// Evaluates many model files against a single native structure in parallel (native parsed once).
#[pyfunction]
#[pyo3(signature = (
    native_path,
    model_paths,
    *,
    mapping=None,
    no_align=false,
    capri_peptide=false,
    small_molecule=false,
    allowed_mismatches=0,
    n_cpu=None,
    search="bnb",
    time_limit=None,
    certify_capri=false,
    float32_compat=false
))]
#[allow(clippy::too_many_arguments)]
fn score_one_vs_many<'py>(
    py: Python<'py>,
    native_path: String,
    model_paths: Vec<String>,
    mapping: Option<String>,
    no_align: bool,
    capri_peptide: bool,
    small_molecule: bool,
    allowed_mismatches: usize,
    n_cpu: Option<usize>,
    search: &str,
    time_limit: Option<f64>,
    certify_capri: bool,
    float32_compat: bool,
) -> PyResult<Bound<'py, PyList>> {
    let config = DockQConfig {
        no_align,
        capri_peptide,
        small_molecule,
        allowed_mismatches,
        mapping,
        n_threads: n_cpu,
        search: parse_search_mode(search)?,
        time_limit_secs: time_limit,
        certify_capri,
        float32_compat,
    };
    let outcomes = py
        .allow_threads(|| core_one_vs_many(&native_path, &model_paths, &config))
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    let list = PyList::empty(py);
    for o in &outcomes {
        list.append(outcome_to_pydict(py, o)?)?;
    }
    Ok(list)
}

/// Evaluates arbitrary `(model_path, native_path)` pairs in parallel.
#[pyfunction]
#[pyo3(signature = (
    pairs,
    *,
    mapping=None,
    no_align=false,
    capri_peptide=false,
    small_molecule=false,
    allowed_mismatches=0,
    n_cpu=None,
    search="bnb",
    time_limit=None,
    certify_capri=false,
    float32_compat=false
))]
#[allow(clippy::too_many_arguments)]
fn score_pairs<'py>(
    py: Python<'py>,
    pairs: Vec<(String, String)>,
    mapping: Option<String>,
    no_align: bool,
    capri_peptide: bool,
    small_molecule: bool,
    allowed_mismatches: usize,
    n_cpu: Option<usize>,
    search: &str,
    time_limit: Option<f64>,
    certify_capri: bool,
    float32_compat: bool,
) -> PyResult<Bound<'py, PyList>> {
    let config = DockQConfig {
        no_align,
        capri_peptide,
        small_molecule,
        allowed_mismatches,
        mapping,
        n_threads: n_cpu,
        search: parse_search_mode(search)?,
        time_limit_secs: time_limit,
        certify_capri,
        float32_compat,
    };
    let outcomes = py
        .allow_threads(|| core_pairs(&pairs, &config))
        .map_err(|e| PyRuntimeError::new_err(e.to_string()))?;

    let list = PyList::empty(py);
    for o in &outcomes {
        list.append(outcome_to_pydict(py, o)?)?;
    }
    Ok(list)
}

/// Runs the `fast-dockq` CLI on `argv` and returns its exit status.
#[pyfunction]
fn _cli_main(py: Python<'_>, argv: Vec<std::ffi::OsString>) -> u8 {
    py.allow_threads(|| dockq_cli::run(argv))
}

#[pymodule]
fn _core(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add(
        "NoNativeInterfaces",
        m.py().get_type::<NoNativeInterfaces>(),
    )?;
    m.add_class::<PyStructure>()?;
    m.add_class::<LigandScorer>()?;
    m.add_function(wrap_pyfunction!(ligand_automorphisms, m)?)?;
    m.add_function(wrap_pyfunction!(load_PDB, m)?)?;
    m.add_function(wrap_pyfunction!(run_on_all_native_interfaces, m)?)?;
    m.add_function(wrap_pyfunction!(score, m)?)?;
    m.add_function(wrap_pyfunction!(score_one_vs_many, m)?)?;
    m.add_function(wrap_pyfunction!(score_pairs, m)?)?;
    m.add_function(wrap_pyfunction!(_cli_main, m)?)?;
    Ok(())
}
