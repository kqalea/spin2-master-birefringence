## Paper 1 v1.2.2 — Manuscript corrections and Lean 4 verification

Patch release. The engines, the archived logs, every scientific number and the physics of the manuscript are unchanged from v1.2.1. This release applies the pre-submission manuscript corrections, corrects one value in the release-notes table below, and records the Lean 4 verification.

> **This is not a detection claim.** The headline number is
> **β_CMB = +0.366° ± 0.168° (stat.) ± 0.610° (syst.)**, i.e. **0.58σ from zero**.

### Manuscript corrections

- **§4.2 restored to exactly four findings.** The 16-spectrum vs 12-cross Monte Carlo mean moved to §4.1 (next to the +0.106° / 1.17σ discussion), the ρ_EB(b₃) extrapolation merged into the first finding, and the duplicated nested `\item` is gone.
- **§4.3 grammar repaired.** The paragraph now reads "Both \texttt{M1} (...) and \texttt{M4} (...) are completely insensitive to the truncation threshold" — the missing subject and left bracket are restored, and the stray `\\` is removed.
- **99.0% → 99.05% everywhere.** All four occurrences now match Eq. (11) and the README.
- **Two reviewer-anticipation notes added.** §2.1/§5.1: NPIPE transfer function at ℓ ≲ 40, parity-preserving isotropic smoothing cancelling in the Minami–Komatsu estimator, and the ℓ ≤ 510 truncation shift of −0.075° (−0.72σ). §4.4: ecliptic scan modulation at L = 2, 4 absorbed by the Δℓ = 20 binning with ⟨χ²/dof⟩ = 1.000, plus the M1/M2/M4 half-spread baseline of ±0.383° next to the conservative ±0.610° envelope.
- **Typography.** `\sloppy` clears the overfull boxes; `paper_1.pdf` rebuilds at 20 pages with 0 error / 0 overfull / 0 undefined reference.

### Release-notes correction

- The degeneracy-free β(α = 0) row now quotes the **PR4** value **+0.277° ± 0.041°** (it previously mixed the PR3 centre +0.247° with the PR4 error bar).

### Lean 4 verification (unchanged proof files, re-checked)

- `lake build`: Build completed successfully (6,374 jobs), **0 error / 0 warning**.
- No `sorry`, `admit`, `axiom`, `native_decide`, `trustCompiler` or `ofReduceBool`.
- `#print axioms` for all 13 theorems stays within `{propext, Classical.choice, Quot.sound}`.

---

## Paper 1 v1.2.1 — Lean appendix path and verification record

Patch release. The engines, the archived logs, every scientific number and the physics of the manuscript are unchanged from v1.2.0. This release fixes one stale file path in Appendix A and records the Lean 4 verification that backs the appendix's claims.

> **This is not a detection claim.** The headline number is
> **β_CMB = +0.366° ± 0.168° (stat.) ± 0.610° (syst.)**, i.e. **0.58σ from zero**.
> The paper's result is that foreground anchoring and mask systematics dominate
> Planck-only birefringence constraints.

---

### The fix: Appendix A cited a file that no longer exists

Appendix A said the formalisation was archived in `formal/MasterBirefringence/MasterBirefringence.lean`. That path existed only briefly: the v1.1.0 rename moved the proof to `formal/MinamiKomatsu.lean` in the same commit that wrote the appendix, and v1.2.0 moved it again into the package layout. The appendix now points at what the release actually ships:

- `formal/MasterBirefringence/MinamiKomatsu.lean` — the 219-line proof;
- `formal/MasterBirefringence.lean` — the entry module that imports it;
- `formal/lake-manifest.json` — the pinned Mathlib dependency set.

No theorem statement, comment or number in the appendix changed — only the path.

### The verification record

The appendix claims the theorems compile with zero warnings, zero `sorry`, zero `native_decide` and zero custom axioms, depending only on `{propext, Classical.choice, Quot.sound}`. A clean rebuild of the shipped package reproduces exactly that:

| check | result |
|---|---|
| `rm -rf .lake/build && lake build` (Lean v4.36.0, Mathlib v4.36.0) | **0 errors / 0 warnings**, 6,374 jobs, `MinamiKomatsu.olean` = 161,696 bytes |
| forbidden tokens (`sorry`, `admit`, custom `axiom`, `native_decide`) | **0 hits** |
| `#print axioms` over all 13 theorems | all inside `{propext, Classical.choice, Quot.sound}` |

The Lean toolchain is not installed on the CI runner, so CI builds and self-tests the Rust engine only; the Lean gate is reproduced locally with:

```bash
cd formal && lake build
```

### Everything else

Unchanged from v1.2.0: the manuscript revision (three reviewer-proof notes and two LaTeX structural fixes), the engine and the archived logs, `.zenodo.json`, the CI continuation guard, and the Fig. 1–3 diagnostics. See the v1.2.0 notes for the full list.

Version strings bumped to `v1.2.1` in the README, `CITATION.cff`, `REPRODUCE.md`, `ZENODO_METADATA.md` and the manuscript.

---

### Headline results (unchanged)

| Quantity | Value |
|---|---|
| **β_CMB** — unified 12-cross `MASTER+D1(ℓ ≤ 510)` | **+0.366° ± 0.168° (stat.) ± 0.610° (syst.)** |
| **Significance from zero** | **0.58σ** — not a detection |
| β(α = 0), degeneracy-free | +0.277° ± 0.041° |
| Δβ_CMB (PR3 → PR4, bit-identical masks) | +0.548° (2.8–3.5σ) |
| Δβ(α = 0), same masks | +0.030° (0.60σ) |
| χ²/dof, eight mask combinations | 0.936–1.076 (all within ±1.5σ) |
| Monte Carlo ⟨χ²/dof⟩, N = 200 | 0.995–1.005 |
| ΔC_b^EB, 143×217 GHz, 72 bins | χ²/dof = 1.046 (+0.28σ) with measured ρ_EB |

---

### Verify the engine yourself in 0.3 s

```bash
rustc -O src/spin2_master_birefringence.rs -o spin2_master_birefringence
./spin2_master_birefringence --self-test
```

Three built-in gates: exact HEALPix RING/NESTED bijection, exact Schulten–Gordon Wigner-3j orthogonality (6.66 × 10⁻¹⁶), and blind EB recovery on an asymmetric 2D mask. No data download required, and CI runs the same three gates on every push. The full Planck PR4/PR3 chain is five commands totalling ~4 h — see [`REPRODUCE.md`](REPRODUCE.md).

---

### Licensing

- **Code** (`src/`, `formal/`): MIT — see [`LICENSE`](LICENSE)
- **Manuscript, figures, logs**: CC BY 4.0 — see [`LICENSE-CC-BY-4.0.txt`](LICENSE-CC-BY-4.0.txt)

The Planck maps are public (Planck Legacy Archive) and are not redistributed here.

---

**Concept DOI** (always resolves to the latest version): [`10.5281/zenodo.24704950`](https://doi.org/10.5281/zenodo.24704950)
