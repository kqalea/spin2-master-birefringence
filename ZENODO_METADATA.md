# Zenodo metadata (copy-paste)

Use these values when editing the Zenodo record for the `v1.1.0` deposit.
The **Concept DOI** is `10.5281/zenodo.24704950` and never changes.

---

## Title

```
Independent Zero-Dependency Spin-2 MASTER Pipeline for Cosmic Birefringence in Planck PR4 and PR3
```

---

## Creators

| Field | Value |
|---|---|
| Family name | `Chen` |
| Given names | `Yen-Fu` |
| ORCID | `0009-0007-5349-6846` |
| Affiliation | `Jecision Co., Ltd.` |

**Remove the bare `kqalea` creator entry.**

---

## Resource type

`Software` (this deposit contains the pipeline) — the manuscript is also archived inside it.

---

## Publication date

`2026-12-01`

---

## Language

`English`

---

## Version

`v1.1.0`

---

## Keywords

```
cosmic microwave background; cosmic birefringence; Planck PR4; NPIPE; spin-2 MASTER; spherical harmonics; foreground systematics; reproducibility; Rust; Lean 4
```

---

## Description (HTML — paste as-is)

```html
<p><strong>Independent, single-file, zero-external-dependency implementation of a Spin-2 MASTER pipeline for cosmic birefringence, applied to Planck PR4 and PR3.</strong></p>

<p>Splitting the observed CMB <em>EB</em> rotation into isotropic cosmic birefringence (&beta;<sub>CMB</sub>) and instrumental polarization-angle miscalibration (&alpha;<sub>&nu;</sub>) depends critically on foreground self-calibration and calibration priors. This release provides the complete analysis pipeline, the archived execution logs, and the manuscript.</p>

<p><strong>Pipeline.</strong> A single Rust source file implements a full-sky spin-2 spherical harmonic transform, a binned spin-2 MASTER decoupler with cross-bin covariance propagation, a mask-weighted inhomogeneous scan-noise (CV&sup2;) variance correction, beam-matched solar-dipole subtraction (D<sub>353</sub>), noise-unbiased cross-split point-source masking, and dilated C&sup2; apodization (max w<sub>core</sub> = 0). No external crates, no HEALPix, no healpy, no NaMaster.</p>

<p><strong>Validation.</strong> Over N = 200 four-band Monte Carlo realizations on the actual Planck PR4 masks (N<sub>side</sub> = 512, &ell; &isin; [51, 730]) with anisotropic ecliptic noise and orthogonal four-quarter PR3/PR4 TOD splits, the pipeline is unbiased (&minus;0.85&sigma;) and achieves &lang;&chi;&sup2;/dof&rang; = 0.995&ndash;1.005. An independent N<sub>side</sub> = 1024 (&ell; &le; 1490) closed-loop dust-EB injection suite verifies unbiased mean recovery under &ell; &le; 510 template truncation.</p>

<p><strong>Result on public Planck data.</strong> On Planck PR4 (R4.00, &ell; &isin; [51, 1490], f<sub>eff</sub> = 0.903) the unified 12-cross MASTER+D<sub>1</sub>(&ell; &le; 510) estimator yields &beta;<sub>CMB</sub> = +0.366&deg; &plusmn; 0.168&deg; (stat.) &plusmn; 0.610&deg; (syst.), i.e. <strong>0.58&sigma; from zero</strong>. All eight PR4/PR3 mask combinations lie within &plusmn;1.5&sigma; of &chi;&sup2;/dof = 1 (0.936&ndash;1.076).</p>

<p><strong>This is not a detection claim.</strong> The paper's actual result is that foreground anchoring and mask systematics dominate Planck-only birefringence constraints. Running the identical binary, bit-identical PR4 masks and the same D<sub>353</sub> template on PR3 leaves both &beta;(&alpha; = 0) (&Delta; = +0.030&deg;, 0.60&sigma;) and the 143&times;217 GHz &Delta;C<sub>b</sub><sup>EB</sup> spectrum (&chi;&sup2;/dof = 1.046, +0.28&sigma; with MC-measured bin-dependent &rho;<sub>EB</sub>) stable, while shifting &beta;<sub>CMB</sub> by +0.548&deg; (2.8&ndash;3.5&sigma;) &mdash; a shift 99.05% aligned with the weakest 5&times;5 Fisher eigenmode of the {&beta;, &alpha;<sub>&nu;</sub>} system.</p>

<p><strong>Contents of this archive.</strong></p>
<ul>
<li><code>src/spin2_master_birefringence.rs</code> &mdash; the complete analysis engine (one Rust file, no external crates)</li>
<li><code>formal/</code> &mdash; Lean 4 proof of the generalized Minami&ndash;Komatsu foreground cancellation (Mathlib only)</li>
<li><code>paper/</code> &mdash; manuscript source, compiled PDF, figures as pure pgfplots, and the 72-bin 143&times;217 GHz EB bandpower data</li>
<li><code>logs/</code> &mdash; complete execution logs; every number in the paper traces to one of these files</li>
<li><code>REPRODUCE.md</code> &mdash; step-by-step instructions sufficient to regenerate every number</li>
</ul>

<p>Code is MIT licensed; the manuscript, figures and logs are CC BY 4.0. The Planck maps themselves are public (Planck Legacy Archive) and are not redistributed here.</p>

<p><strong>Related material.</strong> The manuscript is archived in this deposit and the source repository is at <a href="https://github.com/kqalea/spin2-master-birefringence">github.com/kqalea/spin2-master-birefringence</a>.</p>
```

**Remove any remaining `10.5281/zenodo.XXXXXXX` placeholder.**

---

## Related identifiers

| Relation | Identifier |
|---|---|
| `is supplement to` (arXiv preprint, once posted) | *fill in after arXiv* |
| `is documented by` | `https://github.com/kqalea/spin2-master-birefringence` |

---

## What NOT to change

**The Concept DOI `10.5281/zenodo.24704950` is permanent.** Editing the metadata
does not change it; it always resolves to the latest version.
