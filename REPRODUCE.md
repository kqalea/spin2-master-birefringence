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

## 2. Public Planck Legacy Archive (PLA) Input Data

Download the following public files from the [ESA Planck Legacy Archive](https://pla.esac.esa.int) into `data/`:

* **Planck PR4 (`NPIPE` R4.00 full-mission ring-half splits, 8 FITS files)**:
 * `data/HFI_SkyMap_100,143,217,353-BPassCorrected_2048_R4.00_full-ringhalf-1,2.fits`
* **Planck PR3 (2018 R3.01 half-mission splits, 8 FITS files)**:
 * `data/HFI_SkyMap_100,143,217,353-psb_2048_R3.01_halfmission-1,2.fits`
* **Planck PR3 Baseline Lensed LambdaCDM Theory Spectrum**:
 * `data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt`

*(Note: `data/pr4_eb_143x217.txt` — the 72-bin decoupled PR4 143×217 GHz EB bandpower file — is already included in this repository so readers can inspect the direct differential spectrum test without downloading the 16 GB FITS archive.)*

---

## 3. Full Reproduction Commands

### Step 1: Planck PR4 (`M1`–`M4`, saves bit-identical masks, D_353, and 143× 217 EB spectrum; 413 s)

```bash
./spin2_master_birefringence 
 --band 100GHz:9.66:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-2.fits 
 --band 143GHz:7.22:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-2.fits 
 --band 217GHz:4.90:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-2.fits 
 --band 353GHz:4.92:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-2.fits 
 --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt 
 --save-masks data/v4_masks 
 --save-eb data/pr4_eb_143x217.txt 
 --nside 1024 --lmax 1490 | tee logs/pr4_v5.log
```

### Step 2: Suite A′ — paired 143×217 ρ<sub>EB</sub>(ℓ) measurement (N = 60, the **first 60 Suite A realizations**; 42 min)

```bash
./spin2_master_birefringence 
 --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt 
 --load-masks data/v4_masks 
 --mc-sim 60 --mc-nside 512 --mc-lmax 730 | tee logs/mc_ebrho_v5.log
```

### Step 3: Fixed-Mask Planck PR3 Audit + Direct 143× 217 ΔC<sub>b</sub><sup>EB</sup> Comparison ( 444 s)

```bash
./spin2_master_birefringence 
 --band 100GHz:9.66:data/HFI_SkyMap_100_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_100_2048_R3.01_halfmission-2.fits 
 --band 143GHz:7.22:data/HFI_SkyMap_143_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_143_2048_R3.01_halfmission-2.fits 
 --band 217GHz:4.90:data/HFI_SkyMap_217_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_217_2048_R3.01_halfmission-2.fits 
 --band 353GHz:4.92:data/HFI_SkyMap_353-psb_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_353-psb_2048_R3.01_halfmission-2.fits 
 --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt 
 --load-masks data/v4_masks --load-d353 data/v4_masks/d353.bin 
 --compare-eb data/pr4_eb_143x217.txt --eb-ρ 0.6706,0.5629,0.4152,0.2539 
 --nside 1024 --lmax 1490 | tee logs/pr3_v5_fixedmask.log
```

### Step 4: Suite A (N=200, 131 min) and Suite B (N=20, N<sub>side</sub>=1024, 50 min)

```bash
# Suite A: N=200 full calibration, jackknife scatter, and orthogonal 4-quarter PR3/PR4 correlation
./spin2_master_birefringence 
 --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt 
 --load-masks data/v4_masks 
 --mc-sim 200 --mc-nside 512 --mc-lmax 730 | tee logs/mc200_v4.log

# Suite B: N=20 full-resolution closed-loop dust-EB mean recovery (injected A<sub>dust</sub> = +3.00 deg)
./spin2_master_birefringence 
 --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt 
 --load-masks data/v4_masks 
 --mc-sim 20 --mc-nside 1024 --mc-lmax 1490 --mc-dust-amp 3.0 | tee logs/mc_dust_v4.log
```

---

## 4. Paper-to-Log Traceability Table (`v5` / Release `v1.1.0`)

| Paper Table / Claim | Key Reported Values | Exact Log File & Search Key |
| :--- | :--- | :--- |
| **Table 1** (RMS & 8-mask CV²) | PR4 CV² = 0.126–0.141; PR3 CV² = 0.151–0.235 | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` (`CV²=`) |
| **Table 2** (Suite A N=200) | Bias -0.0271° ± 0.0318° (-0.85σ); ⟨χ²/dof⟩ = 0.995–1.005; ρ(β_CMB) = 0.5923; Drop 353/217/16-vs-12 = 0.95× / 1.07× / 1.03×; M1-M2 = 1.55× | `logs/mc200_v4.log` (`表 3A`, `共享 TOD`) |
| **Table 2** (Suite A' N=60) | ρ<sub>wb</sub> = [0.671, 0.563, 0.415, 0.254] (first 60 Suite A realizations) | `logs/mc_ebrho_v5.log` (`143x217`) |
| **Table 2** (Suite B N=20) | No dust -1.3855° (-16.89σ); D₁(ℓ ≤ 510) bias -0.0644° ± 0.1847° (-0.35σ), A<sub>dust</sub> = +2.780° ± 0.369° | `logs/mc_dust_v4.log` (`閉環恢復`) |
| **Table 3** (PR4 & PR3 `M1`–`M4`) | Primary PR4 `M1` D₁(ℓ≤ 510): +0.366° ± 0.168° (χ²/dof = 0.939); all 8 masks χ²/dof in [0.936, 1.076] | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` (`表 2A`) |
| **Table 4 & §4.2** (PR3--PR4 Audit) | Δβ<sub>CMB</sub> = +0.548° (3.14σ, D₁[ℓ≤ 510]); Δβ(α=0) = +0.030° (0.60σ); 72-bin ΔC<sub>b</sub><sup>EB</sup> χ²/dof = 1.046 (+0.28σ); cos²θ = 99.05% along hatmathbfe_min | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` (`Δ C_bEB`, `e_min`) |
| **Table 5** (Truncation & Full ℓ≤ 510) | 5-point ℓ<sub>dust</sub> scan; full-analysis ℓ≤ 510 shift -0.075° (`M1`), -0.036° (`M4`) | `logs/pr4_v5.log` (`截断扫描`, `全分析截断`) |
| **Table 6** (Leave-One-Band-Out) | PR4 Drop 353 = -0.683° ± 0.376° (-3.12σ [-3.29σ MC-cal]) | `logs/pr4_v5.log`, `logs/pr3_v5_fixedmask.log` (`表 2B`) |
| **Table 7** (Unified Systematic Budget) | σ_syst = ± 0.610° (D₁[ℓ≤ 510]), σ_tot = ± 0.633° (0.58σ) | Computed from Tables 3–5 & `logs/pr4_v5.log` |

---

## 5. Self-Contained Verification Check (Runnable Directly on Archived Logs)

Verify all key archived numbers immediately without external tools:

```bash
grep -E "自檢|CV²|D1 截斷對照 l<=510|D1 16谱对照|全分析截断|Δ C_bEB|72-bin chi2/dof|e_min" 
 logs/pr4_v5.log logs/pr3_v5_fixedmask.log
```

---
