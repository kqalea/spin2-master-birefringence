# Reproduction and Verification Guide

This document provides exact, copy-paste commands to compile and run the zero-dependency Rust pipeline and trace every numerical result reported in `paper/paper_1.pdf` back to the archived logs in `logs/`.

---

## 1. Compilation & Built-In Self-Test (No External Data Needed)

```bash
rustc -O src/spin2_master_birefringence.rs -o spin2_master_birefringence
./spin2_master_birefringence --self-test
```

Expected runtime: ≈ 0.3 s (also verified automatically on every push via `.github/workflows/ci.yml`).

---

## 2. Public Planck Legacy Archive (PLA) input data

Download from the [ESA Planck Legacy Archive](https://pla.esac.esa.int) into `data/`.

### PR4 — `NPIPE` R4.00, bandpass-corrected, full-mission ring halves

| Band | File | FWHM |
|---|---|---|
| 100 GHz | `HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-1.fits` | 9.66' |
| 100 GHz | `HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-2.fits` | 9.66' |
| 143 GHz | `HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-1.fits` | 7.22' |
| 143 GHz | `HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-2.fits` | 7.22' |
| 217 GHz | `HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-1.fits` | 4.90' |
| 217 GHz | `HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-2.fits` | 4.90' |
| 353 GHz | `HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-1.fits` | 4.92' |
| 353 GHz | `HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-2.fits` | 4.92' |

### PR3 — 2018 R3.01, half-mission splits

| Band | File |
|---|---|
| 100 GHz | `HFI_SkyMap_100_2048_R3.01_halfmission-1.fits`, `HFI_SkyMap_100_2048_R3.01_halfmission-2.fits` |
| 143 GHz | `HFI_SkyMap_143_2048_R3.01_halfmission-1.fits`, `HFI_SkyMap_143_2048_R3.01_halfmission-2.fits` |
| 217 GHz | `HFI_SkyMap_217_2048_R3.01_halfmission-1.fits`, `HFI_SkyMap_217_2048_R3.01_halfmission-2.fits` |
| 353 GHz | `HFI_SkyMap_353-psb_2048_R3.01_halfmission-1.fits`, `HFI_SkyMap_353-psb_2048_R3.01_halfmission-2.fits` |

**⚠️ PR3 353 GHz is `HFI_SkyMap_353-psb_2048_R3.01_halfmission-{1,2}.fits` — note the `-psb`; the other three bands have no suffix.**

### Theory spectrum

`COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt`

**Total: 16 FITS files (~2 GB each) plus one theory file (204 KB).**

**Note:** `data/pr4_eb_143x217.txt` — the 72-bin decoupled PR4 143x217 GHz EB bandpower file — is already included in this repository, so the direct differential-spectrum test can be inspected without downloading the 16 GB FITS archive.

---

## 3. Full reproduction commands

Each command below is a single shell statement: the lines are joined by trailing
backslashes, so the whole block can be pasted at once.

### Step 1 — Planck PR4 (M1–M4, masks, D_353, 143x217 EB spectrum; ~413 s)

```bash
./spin2_master_birefringence \
  --band 100GHz:9.66:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --band 143GHz:7.22:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --band 217GHz:4.90:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --band 353GHz:4.92:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --save-masks data/v4_masks \
  --save-eb data/pr4_eb_143x217.txt \
  --nside 1024 --lmax 1490 > logs/pr4_v5.log 2>&1
```

### Step 2 — Planck PR3 on bit-identical PR4 masks (with the measured per-bin rho; ~444 s)

```bash
./spin2_master_birefringence \
  --band 100GHz:9.66:data/HFI_SkyMap_100_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_100_2048_R3.01_halfmission-2.fits \
  --band 143GHz:7.22:data/HFI_SkyMap_143_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_143_2048_R3.01_halfmission-2.fits \
  --band 217GHz:4.90:data/HFI_SkyMap_217_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_217_2048_R3.01_halfmission-2.fits \
  --band 353GHz:4.92:data/HFI_SkyMap_353-psb_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_353-psb_2048_R3.01_halfmission-2.fits \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/v4_masks --load-d353 data/v4_masks/d353.bin \
  --compare-eb data/pr4_eb_143x217.txt \
  --eb-rho 0.6706,0.5629,0.4152,0.2539 \
  --nside 1024 --lmax 1490 > logs/pr3_v5_fixedmask.log 2>&1
```

### Step 3 — Suite A: N = 200 Monte Carlo calibration (~2.2 h)

```bash
./spin2_master_birefringence \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/v4_masks \
  --mc-sim 200 --mc-nside 512 --mc-lmax 730 \
  > logs/mc200_v4.log 2>&1
```

### Step 4 — Suite A': the first 60 Suite A realizations with 143x217 logging (~42 min)

```bash
./spin2_master_birefringence \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/v4_masks \
  --mc-sim 60 --mc-nside 512 --mc-lmax 730 \
  > logs/mc_ebrho_v5.log 2>&1
```

### Step 5 — Suite B: closed-loop dust-EB injection (N = 20, N_side = 1024; ~50 min)

```bash
./spin2_master_birefringence \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/v4_masks \
  --mc-sim 20 --mc-nside 1024 --mc-lmax 1490 --mc-dust-amp 3.0 \
  > logs/mc_dust_v4.log 2>&1
```

**Total: about 4 h on a single 8-core machine.**

### Sanity check of these snippets

Copy any block above into a file and run `bash -n`; it must parse with zero errors.
CI does this automatically on every push (see `.github/workflows/ci.yml`).

---

## 4. Paper-to-Log Traceability Table (`v5` / Release `v1.2.1`)

| Paper Table / Claim | Key Reported Values | Exact Log File & Search Key |
| :--- | :--- | :--- |
| **Table 1** (RMS & 8-mask CV²) | PR4 CV² = 0.126–0.141; PR3 CV² = 0.151–0.235 | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` (`CV²=`) |
| **Table 2** (Suite A N=200) | Bias -0.0271° ± 0.0318° (-0.85σ); ⟨χ²/dof⟩ = 0.995–1.005; ρ(β_CMB) = 0.5923; Drop 353/217/16-vs-12 = 0.95× / 1.07× / 1.03×; M1-M2 = 1.55× | `logs/mc200_v4.log` (`表 3A`, `共享 TOD`) |
| **Table 2** (Suite A' N=60) | ρ<sub>wb</sub> = [0.671, 0.563, 0.415, 0.254] (first 60 Suite A realizations) | `logs/mc_ebrho_v5.log` (`143x217`) |
| **Table 2** (Suite B N=20) | No dust -1.3855° (-16.89σ); D₁(ℓ ≤ 510) bias -0.0644° ± 0.1847° (-0.35σ), A<sub>dust</sub> = +2.780° ± 0.369° | `logs/mc_dust_v4.log` (`閉環恢復`) |
| **Table 3** (PR4 & PR3 `M1`–`M4`) | Primary PR4 `M1` D₁(ℓ≤ 510): +0.366° ± 0.168° (χ²/dof = 0.939); all 8 masks χ²/dof in [0.936, 1.076] | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` (`表 2A`) |
| **Table 4 & §4.2** (PR3--PR4 Audit) | Δβ<sub>CMB</sub> = +0.548° (3.14σ, D₁[ℓ≤ 510]); Δβ(α=0) = +0.030° (0.60σ); 72-bin ΔC<sub>b</sub><sup>EB</sup> χ²/dof = 1.046 (+0.28σ); cos²θ = 99.05% along ê<sub>min</sub> | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` (`Δ C_bEB`, `e_min`) |
| **Table 5** (Truncation & Full ℓ≤ 510) | 5-point ℓ<sub>dust</sub> scan; full-analysis ℓ≤ 510 shift -0.075° (`M1`), -0.036° (`M4`) | `logs/pr4_v5.log` (`截断扫描`, `全分析截断`) |
| **Table 6** (Leave-One-Band-Out) | PR4 Drop 353 = -0.683° ± 0.376° (-3.12σ [-3.29σ MC-cal]) | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` (`表 2B`) |
| **Table 7** (Unified Systematic Budget) | σ_syst = ± 0.610° (D₁[ℓ≤ 510]), σ_tot = ± 0.633° (0.58σ) | Computed from Tables 3–5 & `logs/pr4_v5.log` |

---

## 5. Self-contained verification check (runs directly on the archived logs)

Pull the key archived numbers straight out of the logs — no external tools, no data:

```bash
grep -nE "自檢|非均勻雜訊修正|D1 截斷對照|D1 16谱对照|全分析截断|Delta C_b|72-bin chi2/dof|e_min" logs/pr4_v5.log logs/pr3_v5_fixedmask.log | tee logs/verification.txt
```

The resulting `logs/verification.txt` is committed to the repository, so this check is
an **executed fact** rather than a claim. A CI step re-runs the same grep on every
push to confirm the log strings have not drifted.

---

*Reproduction guide version: v1.2.1*
