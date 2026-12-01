# Reproduction guide

> **Goal**: reproduce every number in the paper from a clean machine.
> **Engine**: `src/spin2_master_birefringence.rs` — one file, zero external dependencies.

---

## 0. Requirements

| Item | Requirement | Notes |
|---|---|---|
| **Hardware** | ≥ 8 cores, 16 GB RAM, 40 GB disk | Tested on an 8c/16T Mac and a 16-thread Linux box |
| **Rust** | `rustc 1.70+` | **No Cargo, no crates** |
| **LaTeX** | `pdflatex` + `pgfplots` + `standalone` | Only for the figures and the manuscript |
| **Python** | 3.8+ (standard library only) | Only for the optional verification script |

**No external CMB packages are used** — no HEALPix, healpy, NaMaster, cfitsio, numpy, or matplotlib.

---

## 1. Data (~16 GB, one-off)

Download from the **Planck Legacy Archive** (https://pla.esac.esa.int) into `data/`.

### PR4 (NPIPE R4.00, bandpass-corrected, full-mission ring halves)

| Band | File | FWHM |
|---|---|---|
| 100 GHz | `HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-{1,2}.fits` | 9.66' |
| 143 GHz | `HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-{1,2}.fits` | 7.22' |
| 217 GHz | `HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-{1,2}.fits` | 4.90' |
| 353 GHz | `HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-{1,2}.fits` | 4.92' |

### PR3 (2018 R3.01, half-mission)

| Band | File |
|---|---|
| 100 / 143 / 217 GHz | `HFI_SkyMap_{100,143,217}_2048_R3.01_halfmission-{1,2}.fits` |
| 353 GHz | `HFI_SkyMap_353-psb_2048_R3.01_halfmission-{1,2}.fits` (note the `-psb`) |

### Theory spectra

`COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt`

**Total: 8 FITS files (~2 GB each) plus one theory file (204 KB).**

---

## 2. Build

```bash
rustc -O src/spin2_master_birefringence.rs -o spin2_master_birefringence
```

**Expected: 0 errors, about 15 s.**

---

## 3. The four runs

### Run 1 — Planck PR4 main analysis (~7 min)

```bash
./spin2_master_birefringence \
  --band 100GHz:9.66:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --band 143GHz:7.22:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --band 217GHz:4.90:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --band 353GHz:4.92:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --save-masks data/masks --save-eb data/masks/pr4_eb_143x217.txt \
  --nside 1024 --lmax 1490 \
  > logs/pr4.log 2>&1
```

Writes the four masks plus `d353.bin` (100 MB each) into `data/masks/`,
and the 143x217 GHz EB spectrum (72 bins).

### Run 2 — Planck PR3 on the PR4 masks (~7.5 min)

```bash
./spin2_master_birefringence \
  --band 100GHz:9.66:data/HFI_SkyMap_100_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_100_2048_R3.01_halfmission-2.fits \
  --band 143GHz:7.22:data/HFI_SkyMap_143_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_143_2048_R3.01_halfmission-2.fits \
  --band 217GHz:4.90:data/HFI_SkyMap_217_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_217_2048_R3.01_halfmission-2.fits \
  --band 353GHz:4.92:data/HFI_SkyMap_353-psb_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_353-psb_2048_R3.01_halfmission-2.fits \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/masks --load-d353 data/masks/d353.bin \
  --compare-eb data/masks/pr4_eb_143x217.txt --eb-rho 0.6706,0.5629,0.4152,0.2539 \
  --nside 1024 --lmax 1490 \
  > logs/pr3_fixedmask.log 2>&1
```

### Run 3 — Monte Carlo calibration, N = 200 (~2.2 h)

```bash
./spin2_master_birefringence \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/masks \
  --mc-sim 200 --mc-nside 512 --mc-lmax 730 \
  > logs/mc200.log 2>&1
```

### Run 4 — Closed-loop dust-EB injection and recovery (~50 min)

```bash
./spin2_master_birefringence \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/masks \
  --mc-sim 20 --mc-nside 1024 --mc-lmax 1490 --mc-dust-amp 3.0 \
  > logs/mc_dust.log 2>&1
```

**Total runtime: about 3.5 h on a single 8-core machine.**

---

## 4. Where each number comes from

**Note:** the run logs were produced during development and some progress lines are
in Chinese. The search strings below are quoted verbatim so that `grep` finds them.

| Quantity in the paper | Log | Search for |
|---|---|---|
| β_CMB = +0.371 ± 0.166 | `pr4.log` | `M1:` and `MASTER      (12跨)` |
| β(α=0) = +0.277 ± 0.040 | same | the `β(α=0)` column on that row |
| χ²/dof, eight combinations | `pr4.log`, `pr3_fixedmask.log` | `MASTER 自檢` and `M1:`–`M4:` |
| CV² per mask | same | `非均勻雜訊修正 CV²` |
| D1 16-spectrum | `pr4.log` | `D1 16谱对照` |
| Dust cut-off scan | `pr4.log` | `D1 截断扫描` |
| Full-analysis ℓ ≤ 510 | `pr4.log` | `全分析截断` |
| Δβ_CMB = +0.521 | `pr4.log` minus `pr3_fixedmask.log` | the `M1:` rows |
| ΔC_b^EB per wide bin | `pr3_fixedmask.log` | `Delta D^EB` |
| ⟨χ²/dof⟩ = 0.995–1.005 | `mc200.log` | table 3A |
| ρ(β_CMB) = 0.5923 | `mc200.log` | `rho(beta_CMB)` |
| Drop-353 / Drop-217 scatters | `mc200.log` | `Drop 353` / `Drop 217` |
| ρ(ΔC_b^EB) per wide bin | `mc_ebrho.log` | `143x217` |
| A_dust recovery | `mc_dust.log` | `尘埃及振幅` |

---

## 5. Manuscript

```bash
cd paper
pdflatex paper_1.tex && pdflatex paper_1.tex && pdflatex paper_1.tex
```

**Expected: 19 pages, 0 errors.**
The three figures in `paper/figs/` are pure pgfplots and compile the same way.

---

## 6. Known pitfalls

| Pitfall | Explanation |
|---|---|
| `TMPDIR` | Some sandboxes need `TMPDIR=/tmp`, otherwise `rustc` fails |
| **PR4 retains the solar dipole** | `I_STOKES` contains a 3,362 μK dipole; use the difference map `D_353 = I_353(matched) − I_143` |
| **PR3 353 GHz filename** | It is `353-psb`, not `353` |
| Mask files are large | `data/masks/` is 500 MB (5 × 100 MB) |
| The MC is sequential | Extra cores help only modestly (~3x on 16 threads) |
| Runs longer than 2 min | Use a background job; foreground shells may time out |

---

## 7. Why the numbers changed between versions

| Version | Correction | Effect |
|---|---|---|
| v2 | baseline | β = +0.403 ± 0.142 |
| v3 | exact cross-bin covariance M⁻¹ΞM⁻ᵀ | β = +0.377 ± 0.163, χ² 1.148 → 1.093 |
| v4 | inhomogeneous-noise CV² correction | χ² 1.023 → 0.936, ρ 0.79 → 0.59 |
| v5 | exact dust-T field and inverse-rotation weights | dust-EB model becomes non-blind |

**Every change was driven by a test, not by tuning.**
