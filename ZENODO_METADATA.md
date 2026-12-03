# Zenodo metadata — copy-paste values

The **Concept DOI** `10.5281/zenodo.24704950` is permanent and always resolves to the latest version.

---

## Title

```
Independent Zero-Dependency Spin-2 MASTER Pipeline for Cosmic Birefringence in Planck PR4 and PR3
```

## Creator

| Field | Value |
|---|---|
| Family name | `Chen` |
| Given names | `Yen-Fu` |
| ORCID | `0009-0007-5349-6846` |
| Affiliation | `Jecision Co., Ltd.` |

Remove the bare `kqalea` creator entry.

## Other fields

| Field | Value |
|---|---|
| Resource type | `Software` |
| Publication date | `2026-12-03` |
| Language | `English` |
| Version | `v1.2.1` |

## Keywords

The Zenodo keyword widget takes **one keyword at a time**: type it, press **Enter**,
and it becomes a separate chip. Do **not** paste a comma- or semicolon-separated list.

Enter these ten, one per line:

```text
cosmic microwave background
cosmic birefringence
Planck PR4
NPIPE
spin-2 MASTER
spherical harmonics
foreground systematics
reproducibility
Rust
Lean 4
```

## Description — Markdown

Paste the block below verbatim into the Zenodo description field.
Even if the editor renders it as plain text, the headings, bullets and table
still read cleanly.

```markdown
### Independent, single-file, zero-external-dependency Spin-2 MASTER pipeline for cosmic birefringence (Planck PR4 / PR3)

Splitting the observed CMB **EB** rotation into isotropic cosmic birefringence (`β_CMB`) and instrumental polarization-angle miscalibration (`α_ν`) depends critically on foreground self-calibration and calibration priors. This deposit provides the complete analysis pipeline, the archived execution logs, and the manuscript.

---

#### Pipeline

A single Rust source file implements:

- a full-sky spin-2 spherical harmonic transform,
- a binned spin-2 MASTER decoupler with cross-bin covariance propagation,
- a mask-weighted inhomogeneous scan-noise (`CV²`) variance correction,
- beam-matched solar-dipole subtraction (`D_353`),
- noise-unbiased cross-split point-source masking,
- dilated `C²` apodization (max `w_core` = 0).

**No external crates, no HEALPix, no healpy, no NaMaster.**

---

#### Validation

Over **N = 200** four-band Monte Carlo realizations on the actual Planck PR4 masks (`N_side` = 512, `ℓ ∈ [51, 730]`) with anisotropic ecliptic noise and orthogonal four-quarter PR3/PR4 TOD splits, the pipeline is **unbiased (−0.85σ)** and achieves **⟨χ²/dof⟩ = 0.995–1.005**.

An independent `N_side` = 1024 (`ℓ ≤ 1490`) closed-loop dust-EB injection suite verifies unbiased mean recovery under `ℓ ≤ 510` template truncation.

---

#### Result on public Planck data

On Planck PR4 (R4.00, `ℓ ∈ [51, 1490]`, `f_eff` = 0.903) the unified 12-cross `MASTER+D1(ℓ ≤ 510)` estimator yields

> **β_CMB = +0.366° ± 0.168° (stat.) ± 0.610° (syst.)** — i.e. **0.58σ from zero**

All eight PR4/PR3 mask combinations lie within **±1.5σ** of χ²/dof = 1 (0.936–1.076).

---

#### ⚠️ This is not a detection claim

The paper's actual result is that **foreground anchoring and mask systematics dominate Planck-only birefringence constraints.**

Running the identical binary, bit-identical PR4 masks and the same `D_353` template on PR3 leaves both

- `β(α = 0)` (Δ = +0.030°, 0.60σ), and
- the 143×217 GHz `ΔC_b^EB` spectrum (χ²/dof = 1.046, +0.28σ with MC-measured bin-dependent `ρ_EB`)

**stable**, while shifting `β_CMB` by **+0.548° (2.8–3.5σ)** — a shift **99.05% aligned** with the weakest 5×5 Fisher eigenmode of the {`β`, `α_ν`} system.

---

#### Contents of this archive

| Path | Contents |
|---|---|
| `src/spin2_master_birefringence.rs` | The complete analysis engine — one Rust file, no external crates |
| `formal/` | Lean 4 proof of the generalized Minami–Komatsu foreground cancellation (Mathlib only) |
| `paper/` | Manuscript source, compiled PDF, figures as pure pgfplots, and the 72-bin 143×217 GHz EB bandpower data |
| `logs/` | Complete execution logs — every number in the paper traces to one of these files |
| `REPRODUCE.md` | Step-by-step instructions sufficient to regenerate every number |

---

#### Licensing and data

- **Code**: MIT
- **Manuscript, figures and logs**: CC BY 4.0
- The Planck maps themselves are public (Planck Legacy Archive) and are **not** redistributed here.

---

#### Links

- **Source repository**: https://github.com/kqalea/spin2-master-birefringence
- **Concept DOI** (always resolves to the latest version): **10.5281/zenodo.24704950**
```
