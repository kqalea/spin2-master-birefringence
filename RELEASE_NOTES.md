## Paper 1 v1.1.2 — runnable reproduction commands

Complete pipeline, archived logs, and manuscript for the Spin-2 MASTER cosmic birefringence analysis of Planck PR4 and PR3.

> **This is not a detection claim.** The headline number is
> **β_CMB = +0.366° ± 0.168° (stat.) ± 0.610° (syst.)**, i.e. **0.58σ from zero**.
> The paper's result is that foreground anchoring and mask systematics dominate
> Planck-only birefringence constraints.

---

### What changed in v1.1.2

Reproduction-artifact fixes only — **no scientific content changed**.

- **Every multi-line command in `REPRODUCE.md` now carries its trailing backslashes**, so each block can be pasted as a single shell statement. Previously the lines were split without continuations: pasting them ran the bare binary and then tried to execute `--band` as a command.
- **`--eb-rho`** is spelled in ASCII (it was briefly written with a Greek ρ, which the parser does not accept).
- **§2 now lists the 16 input files individually**, with the warning that PR3 353 GHz is `HFI_SkyMap_353-psb_...` while the other three bands have no suffix.
- **The verification `grep` in §5 is a single pasteable line**, and its output — `logs/verification.txt` — is committed so the check is an executed fact rather than a claim.
- **New CI step** (`.github/check_continuations.py`) that fails the build if a line of a bash block is followed by an option but does not end with a backslash. `bash -n` cannot catch this, because `--band 100GHz:...` on its own line is perfectly valid syntax.
- Version strings bumped to `v1.1.2`; the manuscript's Data Availability statement now points at this release.

---

### Headline results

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

---

### Licensing

- **Code** (`src/`, `formal/`): MIT — see [`LICENSE`](LICENSE)
- **Manuscript, figures, logs**: CC BY 4.0 — see [`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt)

The Planck maps are public (Planck Legacy Archive) and are not redistributed here.

---

**Concept DOI** (always resolves to the latest version): [`10.5281/zenodo.24704950`](https://doi.org/10.5281/zenodo.24704950)
