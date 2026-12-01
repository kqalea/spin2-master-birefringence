# Reproduction guide

> **目標**：從一台乾淨的機器，重現論文的**每一個數字**。
> **引擎**：`src/phase3/src/spin2_master_birefringence.rs`（單檔、零外部依賴）
> **驗證**：每一步都有對應的 `logs/` 與 `docs/` 稽核。

---

## 0. 環境需求

| 項目 | 需求 | 備註 |
|---|---|---|
| **硬體** | 8 核以上、16 GB RAM、磁碟 40 GB | 實測：8c/16T Mac 與 16 執行緒 Linux 均可 |
| **Rust** | `rustc 1.70+` | **不需要 Cargo**，也不需任何 crate |
| **LaTeX** | `pdflatex` + `pgfplots` + `standalone` | 只有畫圖與編論文需要 |
| **Python** | 3.8+（只用標準庫） | 只有驗證腳本需要 |

**⇒ 沒有任何外部 CMB 套件**（不需 HEALPix / healpy / NaMaster / cfitsio / numpy / matplotlib）。

---

## 1. 取得資料（一次性，約 16 GB）

從 **ESA Planck Legacy Archive**（https://pla.esac.esa.int）下載到 `data/`：

### PR4（NPIPE R4.00，帶通修正，全任務 ring-half）

| 頻段 | 檔案 | FWHM |
|---|---|---|
| 100 GHz | `HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-{1,2}.fits` | 9.66' |
| 143 GHz | `HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-{1,2}.fits` | 7.22' |
| 217 GHz | `HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-{1,2}.fits` | 4.90' |
| 353 GHz | `HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-{1,2}.fits` | 4.92' |

### PR3（2018 R3.01，half-mission）

| 頻段 | 檔案 |
|---|---|
| 100 / 143 / 217 GHz | `HFI_SkyMap_{100,143,217}_2048_R3.01_halfmission-{1,2}.fits` |
| 353 GHz | `HFI_SkyMap_353-psb_2048_R3.01_halfmission-{1,2}.fits`（注意 `-psb`）|

### 理論譜

`COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt`

**⇒ 共 8 個 FITS（各 ~2 GB）＋ 1 個理論譜（204 KB）。**

---

## 2. 編譯

```bash
rustc -O src/phase3/src/spin2_master_birefringence.rs -o ./spin2_master_birefringence
```

**⇒ 預期：`0 error`。約 15 秒。**

---

## 3. 四條指令（依序，全部跑完即得論文所有數字）

### 指令 1：PR4 主分析（~4.5 分鐘）

```bash
././spin2_master_birefringence \
  --band 100GHz:9.66:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_100-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --band 143GHz:7.22:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_143-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --band 217GHz:4.90:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_217-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --band 353GHz:4.92:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-1.fits:data/HFI_SkyMap_353-BPassCorrected_2048_R4.00_full-ringhalf-2.fits \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --save-masks data/v4_masks \
  --save-eb data/v4_masks/pr4_eb_143x217.txt \
  --nside 1024 --lmax 1490 \
  > logs/pr4.log 2>&1
```

**產出**：`data/v4_masks/`（4 個遮罩 + `d353.bin`，各 100 MB）＋ `pr4_eb_143x217.txt`（72 bins）

### 指令 2：PR3 固定 PR4 遮罩 ＋ EB 逐箱比對（~5 分鐘）

```bash
././spin2_master_birefringence \
  --band 100GHz:9.66:data/HFI_SkyMap_100_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_100_2048_R3.01_halfmission-2.fits \
  --band 143GHz:7.22:data/HFI_SkyMap_143_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_143_2048_R3.01_halfmission-2.fits \
  --band 217GHz:4.90:data/HFI_SkyMap_217_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_217_2048_R3.01_halfmission-2.fits \
  --band 353GHz:4.92:data/HFI_SkyMap_353-psb_2048_R3.01_halfmission-1.fits:data/HFI_SkyMap_353-psb_2048_R3.01_halfmission-2.fits \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/v4_masks \
  --load-d353 data/v4_masks/d353.bin \
  --compare-eb data/v4_masks/pr4_eb_143x217.txt \
  --nside 1024 --lmax 1490 \
  > logs/pr3_fixedmask.log 2>&1
```

### 指令 3：MC 仲裁（200 次，~2.2 小時）

```bash
././spin2_master_birefringence \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/v4_masks \
  --mc-sim 200 --mc-nside 512 --mc-lmax 730 \
  > logs/mc200.log 2>&1
```

### 指令 4：尘埃及 EB 閉環復原（20 次，~50 分鐘）

```bash
././spin2_master_birefringence \
  --planck-theory data/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt \
  --load-masks data/v4_masks \
  --mc-sim 20 --mc-nside 1024 --mc-lmax 1490 --mc-dust-amp 3.0 \
  > logs/mc_dust.log 2>&1
```

**⇒ 總耗時：約 3 小時（單一 8 核機器）。**

---

## 4. 數字對照表（論文 → 日誌）

| 論文的數字 | 來自 | 搜尋字串 |
|---|---|---|
| `β_CMB = +0.377 ± 0.163` | `pr4_v4.log` | `M1:` 且 `MASTER      (12跨)` |
| `β(α=0) = +0.277 ± 0.040` | 同上 | 同行的 `β(α=0)` 欄 |
| `χ²/dof = 0.936–1.028` | 同上 | `MASTER 自檢` 與 `M1:–M4:` |
| `CV² = 0.126–0.132` | 同上 | `非均勻雜訊修正 CV²` |
| `D1 ℓ≤510` 對照 | 同上 | `D1 截斷對照` |
| `4×4 α` 矩陣 | 同上 | `4x4 α_ν 相關子矩陣` |
| `Δβ_CMB = +0.521` | `pr3_v4_fixedmask.log` | `M1:` 且 `固定`,加 `pr4_v4.log` 相減 |
| `ΔC_b^EB` 四寬箱 | 同上 | `Delta D^EB` |
| `⟨χ²/dof⟩ = 0.995–1.005` | `mc200_v4.log` | 表 3A |
| `ρ(β_CMB) = 0.5923` | 同上 | `rho(beta_CMB)` |
| `Drop 353/217` 經驗散度 | 同上 | `Drop 353` / `Drop 217` |
| `A_dust` 復原 | `mc_dust_v4.log` | `尘埃及振幅 A_dust 復原檢驗` |
| 56 個遮罩診斷 | 上述 | `MASTER 自檢` |

---

## 5. 自動驗證

```bash
# 文件格式（表格、內部連結）
（見 §5）

# 公理書 485 個數字 vs 78 份日誌
（見 §5）

# 所有文件 547 個數字
（見 §5）

# 論文 378 個小數 + 37 項主張 + 推導值
python3 tools/verify_paper1_numbers.py
```

**⇒ 四項全過才算重現成功。**

---

## 6. 編論文

```bash
cd paper
pdflatex paper_1.tex && pdflatex paper_1.tex && pdflatex paper_1.tex
```

**⇒ 預期 17 頁、0 錯誤。**

三張圖在 `paper/figs/`，也是純 LaTeX（pgfplots），用 `pdflatex` 直接編。

---

## 7. 已知的坑（重現時會遇到）

| 坑 | 說明 |
|---|---|
| **`TMPDIR`** | 某些沙箱要設 `TMPDIR=/tmp`，否則 `rustc` 失敗 |
| **PR4 保留太陽偶極** | `I_STOKES` 含 3,362 μK 偶極，須用 `D_353 = I_353(matched) − I_143` |
| **PR3 353 GHz 檔名** | 是 `353-psb`（帶 `-psb`），不是 `353` |
| **遮罩檔很大** | `data/v4_masks/` 共 500 MB（5 × 100 MB）|
| **MC 是序列的** | 多核心幫助有限（實測 16 核只快 ~3.2×）|
| **跑超過 2 分鐘** | 一定要用背景 job，前景會被逾時砍掉 |

---

## 8. 與 v2/v3 的差異（為何數字變了）

| 版本 | 修正 | 數字變化 |
|---|---|---|
| **v2** | 基線 | `β = +0.403 ± 0.142` |
| **v3** | 協方差傳播 `Ξ^dec = M⁻¹Ξ^raw M⁻ᵀ` | `β = +0.377 ± 0.163`、`χ² 1.148→1.093` |
| **v4** | 非均勻雜訊 `CV²` 修正 | `χ² 1.023→0.936`、`ρ 0.79→0.59` |
| **v4** | `dust_alm.t` ＋ 逆旋轉權重 | 尘埃及復原從「瞎子」變「能回收」|

**⇒ 每一輪都是往誠實的方向修，代價是數字會動。**

---

*文件版本：v4 final · 對應 commit `5c26662`*
