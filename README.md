# spin2-master-birefringence

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24704950.svg)](https://doi.org/10.5281/zenodo.24704950)

**A single-file, zero-dependency pipeline for cosmic birefringence, used here to
quantify — not resolve — the foreground and instrumental-anchoring systematics that
dominate the Planck β<sub>CMB</sub> measurement.**

This repository contains everything needed to reproduce the results of:

> *Independent Zero-Dependency Spin-2 MASTER Pipeline for Cosmic Birefringence in
> Planck PR4 and PR3: Inhomogeneous-Noise Covariance, Closed-Loop Validation, and
> Foreground-Anchoring Systematics*
>
> (in preparation; arXiv link to follow)

---

## What is here

| Path | Contents |
|---|---|
| `src/spin2_master_birefringence.rs` | **The entire analysis engine — one Rust file, no external crates** |
| `formal/` | Lean 4 proof of the generalized Minami–Komatsu cancellation (Mathlib only) |
| `paper/paper_1.tex` | The manuscript |
| `paper/figs/` | All three figures as pure pgfplots (no matplotlib) |
| `logs/` | Complete run logs — every number in the paper traces here |
| `REPRODUCE.md` | Step-by-step reproduction instructions |

---

## Quick start

```bash
# 1. Build (needs rustc >= 1.70; no cargo, no crates)
rustc -O src/spin2_master_birefringence.rs -o spin2_master_birefringence

# 2. Download the Planck maps (see REPRODUCE.md for the exact file list)
#    ~16 GB from the Planck Legacy Archive

# 3. Run the main analysis
./spin2_master_birefringence \
  --band 100GHz:9.66:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  ... \
  --nside 1024 --lmax 1490 | tee logs/pr4.log
```

**Full instructions, including the four commands that generate every number in the
paper, are in [REPRODUCE.md](REPRODUCE.md).**

---

## Design principles

1. **Single file, zero dependencies.** No HEALPix, no healpy, no NaMaster, no cfitsio,
   no numpy, no matplotlib. Spherical harmonics, the FITS reader, the mask
   construction, and the likelihood are all implemented in the same file.
2. **Every number is traceable.** The `logs/` directory contains the complete output
   of every run; the paper's numbers can be matched line by line.
3. **Nothing is tuned to pass.** Thresholds are never widened to obtain a detection.
   Open issues are recorded rather than hidden.

---

## Key results

| Quantity | Value |
|---|---|
| **β<sub>CMB</sub>** (MASTER, unified D₁[ℓ≤510]) | **+0.366° ± 0.168° (stat.) ± 0.610° (syst.)** |
| **Significance from zero** | **0.58σ** — *not a detection* |
| β(α = 0) (degeneracy-free) | +0.247° ± 0.041° |
| Δβ<sub>CMB</sub> (PR3 → PR4, identical masks) | +0.548° (2.8–3.5σ) |
| Δβ(α = 0) (same masks) | +0.030° (0.60σ) |
| χ²/dof, eight mask combinations | 0.936–1.076 (all < 1.5σ) |
| MC calibration of ⟨χ²/dof⟩ | 0.995–1.005 (N = 200) |

**What this paper does and does not claim.** It does **not** report a detection of
cosmic birefringence: after a single, empirically anchored foreground budget the
signal is 0.58σ from zero. What it does report is a **methodology** (exact MASTER
covariance propagation, exact inhomogeneous-noise calibration) and an **audit**:
with bit-identical masks and dust templates, the PR3→PR4 shift in β is 0.55°, while
the α-free combination moves by only 0.03°. The PR3–PR4 difference is therefore
almost entirely a foreground-anchoring effect, not a new measurement.

---

## Formal verification

```bash
cd formal
lake exe cache get   # fetch Mathlib oleans
lake build
```

The Lean development imports **only** `Mathlib.Tactic`.

---

## License

This repository is **dual-licensed**; which license applies depends on the file.

| Path | License | File |
|---|---|---|
| `src/` (the Rust engine) | **MIT** | [`LICENSE`](LICENSE) |
| `formal/` (the Lean 4 development) | **MIT** | [`LICENSE`](LICENSE) |
| `paper/` (manuscript, PDF, figures) | **CC BY 4.0** | [`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt) |
| `logs/`, `README.md`, `REPRODUCE.md` | **CC BY 4.0** | [`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt) |

In short: **use the code freely, cite the paper.**

```
MIT      — permissive; retain the copyright notice.
CC BY 4.0 — share and adapt for any purpose with attribution.
```

---

## Data

The Planck maps are public and are **not** redistributed here.
See [REPRODUCE.md](REPRODUCE.md) for the exact filenames and the archive
(Planck Legacy Archive, https://pla.esac.esa.int).
