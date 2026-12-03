## Paper 1 v1.2.0 — manuscript revision and validation fixes

Complete pipeline, archived logs, and the revised manuscript for the Spin-2 MASTER cosmic birefringence analysis of Planck PR4 and PR3.

> **This is not a detection claim.** The headline number is
> **β_CMB = +0.366° ± 0.168° (stat.) ± 0.610° (syst.)**, i.e. **0.58σ from zero**.
> The paper's result is that foreground anchoring and mask systematics dominate
> Planck-only birefringence constraints.

---

### What changed in v1.2.0

The analysis engine (`src/`), the archived logs (`logs/`) and every scientific number are **unchanged** from v1.1.2. This release carries the revised manuscript plus the metadata, Lean and CI fixes around it.

**Manuscript — `paper/paper_1.tex`, recompiled 20-page PDF**

Three reviewer-proof notes were added, each answering one objection a referee can be expected to raise:

1. **Analysis window.** `ℓ_min = 51` sits above the NPIPE transfer-function roll-off (`ℓ ≲ 40`), so no measured `β` is divided by a suppressed response. The 12-cross combination uses only cross-frequency spectra and therefore removes the leading `ringhalf`-correlated noise term, with the residual 16-spectrum vs. 12-cross difference of `+0.106°` carried explicitly in the systematic budget. Parity-preserving isotropic pixel or beam smoothing cancels to first order in the Minami–Komatsu estimator, and truncating the whole analysis at `ℓ ≤ 510` shifts `β` by only `−0.075°` (`−0.72σ`).
2. **Ecliptic scan modulation.** The modulation is concentrated at `L = 2, 4 ≪ Δℓ = 20`, so any cross-bin coupling is absorbed by the `Δℓ = 20` binning; the Suite A calibration gives `⟨χ²/dof⟩ = 1.000`, which verifies this directly instead of assuming it.
3. **Sky-fraction budget term.** The `±0.518°` term is dominated by `M3`, whose own statistical error is `±0.526°` and which therefore cannot be separated from noise at its own precision. Excluding `M3`, the `M1`/`M2`/`M4` half-spread is `±0.207°`, giving a baseline systematic of `±0.383°` in quadrature with the other four terms. The headline keeps the conservative `±0.610°` envelope and quotes `±0.383°` explicitly, so the masking choice is visible and no statistical scatter is counted twice.

Two LaTeX structural bugs were also fixed before submission: a doubled `\item \textbf{` in the fixed-mask findings list, and a missing opening parenthesis in the five-point `ℓ_dust` boundary scan. Neither changed a number.

The Data Availability statement now points at release `v1.2.0`.

**Lean 4 formalisation — package layout fixed**

`formal/MasterBirefringence.lean` imported `MasterBirefringence.MasterBirefringence`, a module that no longer existed after the proof file was renamed. The proof now lives in `formal/MasterBirefringence/MinamiKomatsu.lean`, the entry module imports it, and `formal/lake-manifest.json` is committed so the Mathlib dependency set is pinned. The Lean package is **not** built by CI (the runner has no Lean toolchain); it remains the symbolic companion to the paper, not part of the numeric pipeline.

**CI — the continuation checker can no longer silently become a no-op**

The checker now keys on indentation rather than on "the next line starts with `--`", which missed a broken pipe continuation. `.github/test_continuations.py` is a regression guard that deliberately breaks a block and fails if the checker passes it; both run on every push.

**Metadata and figure diagnostics**

- `.zenodo.json` added, so future Zenodo records are deposited with title, description, creator/ORCID, keywords and licence already filled in.
- The diagnostics behind Figs. 1–3 (`paper/figs/fig1_mask_diagnostics`, `fig2_mask_evolution`, `fig3_jackknife` — `.log` and `.pdf`) are now committed, so the figure numbers trace to archived output.
- Version strings bumped to `v1.2.0` in the README, `CITATION.cff`, `REPRODUCE.md`, `ZENODO_METADATA.md` and the manuscript.

---

### Headline results (unchanged)

| Quantity | Value |
|---|---|
| **β_CMB** — unified 12-cross `MASTER+D1(ℓ ≤ 510)` | **+0.366° ± 0.168° (stat.) ± 0.610° (syst.)** |
| **Significance from zero** | **0.58σ** — not a detection |
| β(α = 0), degeneracy-free | +0.247° ± 0.041° |
| Δβ_CMB (PR3 → PR4, bit-identical masks) | +0.548° (2.8–3.5σ) |
| Δβ(α = 0), same masks | +0.030° (0.60σ) |
| χ²/dof, eight mask combinations | 0.936–1.076 (all within ±1.5σ) |
| Monte Carlo ⟨χ²/dof⟩, N = 200 | 0.995–1.005 |
| ΔC_b^EB, 143×217 GHz, 72 bins | χ²/dof = 1.046 (+0.28σ) with measured ρ_EB |

---

### Verify it yourself in 0.3 s

```bash
rustc -O src/spin2_master_birefringence.rs -o spin2_master_birefringence
./spin2_master_birefringence --self-test
```

Three built-in gates: exact HEALPix RING/NESTED bijection, exact Schulten–Gordon
Wigner-3j orthogonality (6.66 × 10⁻¹⁶), and blind EB recovery on an asymmetric 2D
mask with dilated C² apodization core zeroing. **No data download required**, and
CI runs the same three gates on every push.

The full Planck PR4/PR3 chain is five commands totalling ~4 h — see
[`REPRODUCE.md`](REPRODUCE.md).

---

### Contents

| Path | What it is |
|---|---|
| `src/spin2_master_birefringence.rs` | The complete analysis engine — one Rust file, zero external crates |
| `formal/` | Lean 4 proof of the generalized Minami–Komatsu foreground cancellation (Mathlib only) |
| `paper/` | Manuscript source, compiled 20-page PDF, pure-pgfplots figures, and the 72-bin 143×217 GHz EB band power data |
| `logs/` | Complete execution logs — every number in the paper traces to one of these files |
| `REPRODUCE.md` | Step-by-step commands plus a paper-table → log-file traceability index |
| `.zenodo.json` | Zenodo deposit metadata for this and future versions |

---

### Licensing

- **Code** (`src/`, `formal/`): MIT — see [`LICENSE`](LICENSE)
- **Manuscript, figures, logs**: CC BY 4.0 — see [`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt)

The Planck maps are public (Planck Legacy Archive) and are not redistributed here.

---

**Concept DOI** (always resolves to the latest version): [`10.5281/zenodo.24704950`](https://doi.org/10.5281/zenodo.24704950)
