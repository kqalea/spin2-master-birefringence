# spin2-master-birefringence

[![CI Self-Test](https://github.com/kqalea/spin2-master-birefringence/actions/workflows/ci.yml/badge.svg)](https://github.com/kqalea/spin2-master-birefringence/actions/workflows/ci.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24704950.svg)](https://doi.org/10.5281/zenodo.24704950)

**Independent, single-file, zero-external-dependency Rust Spin-2 MASTER pipeline for cosmic birefringence in Planck PR4 and PR3: inhomogeneous scan-noise (CV²) covariance calibration, closed-loop validation, and foreground-anchoring systematics.**

> **Paper status**: *In preparation* for *JCAP* / *RASTI* (preprint PDF archived in [`paper/paper_1.pdf`](paper/paper_1.pdf)).  
> **Not a new detection claim**: On public Planck Legacy Archive PR4 maps (`R4.00_full-ringhalf`), our unified 12-cross `MASTER+D1(l <= 510)` estimator yields **β<sub>CMB</sub> = +0.366° ± 0.168° (stat.) ± 0.610° (syst.)** (0.58σ total), demonstrating quantitatively that foreground-anchoring and mask systematics dominate Planck-only birefringence constraints.

---

## Key Results (`v5` / Release `v1.2.1`)

All numbers below are directly traceable to the archived execution logs in [`logs/`](logs/) (see [`REPRODUCE.md`](REPRODUCE.md) for the exact log-to-table index).

| Quantity / Test | Result | Log Source |
| :--- | :--- | :--- |
| **Primary PR4 `M1` (`MASTER+D1`, ℓ ≤ 510, 12 cross)** | **β<sub>CMB</sub> = +0.366° ± 0.168° (stat.) ± 0.610° (syst.)** — 0.58σ total; χ²/dof = 0.939 | `logs/pr4_v5.log` |
| **Alternative PR4 `M1` (`MASTER+D1`, full ℓ / no dust)** | +0.374° ± 0.167° ± 0.456° (0.77σ) / +0.371° ± 0.166° ± 0.635° (0.57σ) | `logs/pr4_v5.log` |
| **Un-degenerated total rotation β(α=0) (PR4 vs. PR3)** | +0.277° ± 0.041° vs. +0.247° ± 0.054° (Δ = +0.030°, 0.60σ) | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` |
| **Fixed-mask PR3 → PR4 shift (Δβ<sub>CMB</sub>)** | +0.548° (3.14σ, 95% ρ-CI 2.83σ–3.49σ, D₁[ℓ ≤ 510]); +0.524° (no dust); **99.05%** along weakest 5×5 Fisher eigenmode **ê<sub>min</sub>** | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` |
| **Direct 143×217 GHz ΔC<sub>b</sub><sup>EB</sup> (PR4 − PR3, 72 bins)** | χ²/dof = 1.046 (+0.28σ) using MC-measured ρ<sub>EB</sub>(ℓ) ∈ [0.254, 0.671]; all 4 broad bins within ±1.34σ | `logs/pr3_v5_fixedmask.log`, `logs/mc_ebrho_v5.log` |
| **Goodness-of-fit across all 8 PR4 & PR3 masks (`M1`–`M4`)** | χ²/dof ∈ [0.936, 1.076] (every combination within ±1.5σ of unity after per-mask CV² calibration) | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` |
| **Suite A (N = 200, N<sub>side</sub> = 512, real `M1`/`M2` masks)** | Bias −0.027° ± 0.032° (−0.85σ); ⟨χ²/dof⟩ = 0.995–1.005; 68%/95% coverage 68.5–72.0% / 94.0–98.0%; ρ(β<sub>CMB</sub>) = 0.592 [0.494, 0.676] | `logs/mc200_v4.log` |
| **Suite B (N = 20, N<sub>side</sub> = 1024, injected A<sub>dust</sub> = +3.00°)** | No-dust bias −1.386° (−16.9σ) → D₁(ℓ ≤ 510) de-biased −0.064° ± 0.185° (−0.35σ), recovered A<sub>dust</sub> = +2.78° ± 0.37° (−0.60σ) | `logs/mc_dust_v4.log` |

---

## Quick Start (Zero Dependencies, 0.3 s Built-In Self-Test)

Only `rustc` (Rust standard library; no Cargo crates, no `cfitsio`, no `healpy`, no `NaMaster`) is required:

```bash
rustc -O src/spin2_master_birefringence.rs -o spin2_master_birefringence
./spin2_master_birefringence --self-test
```

The built-in self-test verifies:

1. Exact HEALPix `RING`/`NESTED` bijection and geometric downgrade bit-alignment;
2. Exact Schulten–Gordon Spin-2 Wigner-3j orthogonality to 6.66 × 10⁻¹⁶;
3. Dilated C² apodization core zeroing (max w<sub>core</sub> = 0.000000) and two-band blind recovery on an asymmetric 2D mask (≈ 0.3 s).

See [`REPRODUCE.md`](REPRODUCE.md) for full Planck PR4/PR3 execution commands, public PLA data download notes, and log-to-paper cross-references.

---

## Repository Structure

```text
spin2-master-birefringence/
├── src/spin2_master_birefringence.rs   # Complete single-file zero-dependency Rust engine
├── logs/                               # Complete unmodified numerical execution logs
│   ├── pr4_v5.log                      # Planck PR4 (M1-M4, CV², D1 truncation scans, full ℓ<=510)
│   ├── pr3_v5_fixedmask.log            # Planck PR3 on bit-identical PR4 masks & D_353 + ΔC_b^EB
│   ├── mc200_v4.log                    # Suite A: N=200 calibration, jackknife scatter, 4-quarter ρ
│   ├── mc_ebrho_v5.log                 # Suite A': first 60 Suite A realizations logging 143x217 ρ_EB(ℓ)
│   ├── mc_dust_v4.log                  # Suite B: N=20 Nside=1024 closed-loop dust-EB mean recovery
│   └── verification.txt                # Output of the self-contained grep in REPRODUCE.md §5
├── formal/                             # Auxiliary Lean 4.36 symbolic algebraic identity proofs
├── paper/                              # Manuscript PDF, LaTeX source, pure-LaTeX figures, and 72-bin EB spectrum
├── .github/workflows/ci.yml            # CI: build, --self-test, zero-crate check, snippet syntax
├── .github/check_continuations.py       # CI: every multi-line command ends with a backslash
├── .github/test_continuations.py        # CI: regression test for the checker above
├── .zenodo.json                        # Zenodo deposit metadata for this and future versions
├── CITATION.cff                        # Machine-readable citation metadata
├── LICENSE                             # MIT license (code)
├── LICENSE-CC-BY-4.0.txt               # CC BY 4.0 license (manuscript, figures, logs)
├── LICENSING.md                        # Dual-licensing summary
└── REPRODUCE.md                        # Step-by-step reproduction & log audit guide
```

---

## License & Citation

* **Code**: MIT License ([`LICENSE`](LICENSE)). **Manuscript, figures, and logs**: CC BY 4.0 ([`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt)). See [`LICENSING.md`](LICENSING.md).
* **Author**: Yen-Fu Chen (ORCID: [0009-0007-5349-6846](https://orcid.org/0009-0007-5349-6846), `dev@jecision.com`)
* **Archival Concept DOI (always resolves to the latest version)**: [`10.5281/zenodo.24704950`](https://doi.org/10.5281/zenodo.24704950)

```bibtex
@software{chen_spin2_master_2026,
  author       = {Chen, Yen-Fu},
  title        = {Independent Zero-Dependency Spin-2 MASTER Pipeline for Cosmic
                  Birefringence in Planck PR4 and PR3},
  year         = {2026},
  version      = {v1.2.1},
  doi          = {10.5281/zenodo.24704950},
  url          = {https://github.com/kqalea/spin2-master-birefringence},
  note         = {Concept DOI; resolves to the latest version}
}
```