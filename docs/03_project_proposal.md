# Project plan for the Genovesio internship: question, critique, design

Written 18 October 2026 (Paris). Companion files: `01_genovesio_profile.md` (who he is, what his team is doing, with sources) and `02_field_landscape.md` (what the field says is open, with sources). Every dataset number below marked [checked] was computed in this session from downloaded metadata, not taken from a paper.

## 0. The recommendation in one paragraph

**Question.** When a compound or a gene knockout changes the morphology of one human cell line, how much of that change is a property of the perturbation and how much is a property of the cell? In other words: does a Cell Painting signature measured in U2OS (the only cell line in the 116k-compound JUMP atlas) transfer to A549, HUVEC, HepG2 or primary hepatocytes, for which perturbations, up to what ceiling, and can a model trained on several lines predict the morphological response of a perturbation in a line it has never seen perturbed, with a calibrated confidence per prediction?

**Why it survives the "why" chain.** JUMP cost millions and is the field's main atlas, yet it is one osteosarcoma line; Genovesio's own Communications Biology 2026 paper names this as its first limitation. Industry screens disease-relevant cells. Nobody has quantified the transferable fraction with proper ceilings, nobody has tried to predict it, and no public paper trains on several lines and evaluates on a held-out line (Prophet comes closest but its Cell Painting data is single-line). The question is the imaging twin of the one Matin already answered for transcriptomics in his Virtual Cell Challenge entry (generic/specific decomposition, transfer ceiling, noise ceiling, source-disagreement uncertainty), so the methods, the code skeleton and the mindset exist. The data exist, public and small enough for a laptop: 1,163 compounds shared between JUMP (U2OS) and LINCS (A549), 1,294 shared between JUMP and RxRx3-core (HUVEC), 632 in all three, 557 CRISPR genes shared between JUMP and RxRx3-core, plus the JUMP pilot with 302 compounds, 160 CRISPR genes and 175 ORFs measured in A549 and U2OS side by side in one lab [all checked].

**Why Genovesio in particular.** It extends his newest model (Avité et al. 2026, molecule-conditioned neural optimal transport on JUMP) by one axis, cellular context, which his paper lists as the natural next step together with genetic perturbations. It uses his lab's signature stance (honest baselines, cell-count controls, scepticism about models that only learn low-level statistics). It answers the question written on his team's web page: "What phenotype ranges do these perturbations produce, and how are they related to each other and to their molecular sources?" And it has an immediate industrial reading for his CIFRE partner Iktos: can a public atlas be ported to a client's cell model, or must the client screen?

## 1. What I learned about Genovesio that changes the strategy

Facts (sources in `01_genovesio_profile.md`):

- Nearly every PhD student in his team first did an M2 internship there, and several M2 interns became first authors (ICML 2026, ECCV BIC 2026, CVPR workshop 2025, NeurIPS workshop 2026, Malaria Journal 2026). The internship is his recruitment pipeline. The bar is "could this become a first-author workshop or journal paper in six months".
- His 2026 output has three lines: JUMP-scale Cell Painting as a drug-discovery instrument (Communications Biology, PhenoSeeker, CIFRE with Iktos); transport and diffusion models that predict phenotypes from molecules or reconstruct dynamics from snapshots (ECCV BIC, ICML, Static2Dynamic); and a critical benchmarking stance (ICML 2026 "What are we really learning?").
- Two PhD students already own the obvious continuations: Pierre Pauchet (generative molecules conditioned on phenotype) and Maxime Sanchez (mechanism of action, multimodal, Iktos). Thomas Boyer and Arnaud Aillaud own dynamics. A proposal that sits on top of one of those theses looks like a request to do a PhD student's work. A proposal that adds an orthogonal axis (cellular context) to the shared framework complements them.
- He pursues questions for years (visual pseudotime was in his 2019 thesis proposal and became a 2026 preprint). A proposal framed as a long-lived question, not a one-off benchmark, matches him.
- He replied politely but formally: subjects are set by early December and sent to master administrators; you must apply to one. The realistic move is to apply to the closest posted subject and attach a two-page proposal with a preliminary figure that shows you already started and already think like his lab. 

## 2. Candidate questions and why most of them die

I generated eight candidates that match his interests and the field's open problems, then attacked each as a strict professor would. Verdicts:

| # | Candidate | Strongest objection | Verdict |
|---|---|---|---|
| A | Predict Cell Painting phenotype from chemical structure under scaffold splits; can the model anticipate phenotypic activity cliffs? | It is the explicit future work of Avité et al. 2026 and the territory of Pauchet's and Sanchez's theses; your contribution would be an evaluation protocol on their model. Also, Moshkov et al. 2023 and PhenMol 2026 already study structure/phenotype under scaffold splits for bioactivity. | Good internship subject if **he** offers it; weak as **your** proposal. Kept as Plan B. |
| B | How much of JUMP-wide phenotypic similarity (and therefore similarity-based compound selection) is explained by cell count or toxicity? | Sharp and quick, and he co-wrote the cell-count caveat himself (ICML 2026), but as a standalone it reads as an audit of his own tool (PhenoSeeker). Seal et al. 2026 already made the general point. | Folded into the main project as a mandatory control (every result reported after count matching). |
| C | Honest ceilings and calibrated metrics for predicting morphological responses of unseen perturbations (the Ahlmann-Eltze debate transposed to images) | Valuable, but "benchmark only"; a professor asks "what did you discover about cells?" Answer: nothing, only about models. | Folded in: ceilings and calibrated metrics are the evaluation layer of the main project, not the question. |
| D | Branching pseudotime microscopy with uncertainty on future fates | Needs image-level diffusion training on GPUs you do not have before April, and it is Boyer's thesis. | Dropped. |
| E | Morphology to transcriptomics cross-modal prediction (JUMP to L1000 or Tahoe-100M) | Pairing is by treatment, not by cell; PhenoSeq and Bendidi's ICML 2025 paper occupy it; the fundamental gap (no same-cell paired data) cannot be fixed computationally. | Dropped as the main question; the shared compounds with L1000 become one optional covariate. |
| F | Dose and time as continuous conditions for morphology prediction | Real gap (arXiv:2608.16424 is a proof of concept), but mostly a modelling exercise; the biology is already known (dose response exists). | Folded in: dose and time are nuisance axes the main project must handle (LINCS 6 doses, RxRx3 8 doses, pilot 2 time points). |
| G | A microscopy foundation model benchmark with interventional cell-count controls | It is Svatko's thesis. | Dropped. |
| **H** | **Does a perturbation's morphological signature transfer across cell lines, and can it be predicted in an unseen line with calibrated confidence?** | See the full interrogation in section 6. The objections (batch versus biology, dose and time mismatch, few lines, known cell-line dependence) each have a design answer. | **Selected.** |

Alternatives a professor would say are "cheaper or better" than H, and why they are not:
- "Just screen the compounds in the new line." For 20 compounds yes; for an atlas of 116k compounds in each disease-relevant line, no. The point of the question is to know *when* screening is unnecessary and when it is unavoidable. The output is a decision tool, not a replacement for screening.
- "Use transcriptomics, CMap has many lines." Transcriptomic cross-line transfer is a different modality with a known answer (partial). Morphology is what industry runs at scale (JUMP, Recursion), and its cross-line behaviour is undocumented beyond two descriptive papers. The two are complementary (Way et al. 2022), so the morphological answer is needed in its own right.
- "Cell-line dependence is obvious, Lejal 2024 showed profiles cluster by line." Clustering by line says the *baseline* differs. It says nothing about whether the *displacement* caused by a compound, relative to each line's own controls, is shared. That is the quantity nobody has measured with ceilings, and the one that matters for prediction.

## 3. The selected project

### 3.1 Title (working)

*How much of a cell's morphological response to a perturbation belongs to the perturbation? Transfer ceilings, honest baselines and calibrated prediction of Cell Painting phenotypes in unseen cellular contexts.*

### 3.2 Hypotheses (to be pre-registered in the repository before any result is seen)

- **H1 (conserved fraction).** After per-line, per-plate normalisation, the direction of a compound's effect is partly conserved across lines. The conserved fraction, measured against the within-line replicate ceiling, varies strongly by mechanism of action: cytoskeleton, proteasome, HDAC, DNA damage and mitotic agents transfer; receptor- and pathway-specific agents transfer only where the target is expressed.
- **H2 (activity transfers more than direction).** Whether a compound is phenotypically active (distance from controls above a threshold) transfers better than what it does. If true, the JUMP preselection pipeline (Sanchez et al. 2026) is portable even where the signature is not.
- **H3 (biology, not batch).** The cell-line effect exceeds the site effect. Test: same compounds (JUMP-Target-2, 302 compounds) in the same line across 12 sites, versus the same compounds in two lines in the same lab (cpg0000 pilot).
- **H4 (prediction).** A context-conditioned transport model trained on several lines predicts the response in a held-out line better than copying the U2OS signature and better than a linear map, but stays below the transfer ceiling; the remaining gap is line-specific and is partly predictable from the line's basal state (DMSO morphology, CCLE expression of the target).
- **H5 (knowing when it is guessing).** Disagreement between source lines plus conformal calibration gives per-prediction uncertainty that ranks errors (selective prediction curve above chance), and the ranking transfers to the held-out line.
- **H6 (genetic perturbations).** For the 557 CRISPR genes shared by JUMP (U2OS) and RxRx3-core (HUVEC), knockout signatures transfer less than compound signatures overall, but essential-gene knockouts transfer as well as cytotoxic compounds.
- **H0 (confound).** Part of apparent transfer is cell count. All of H1 to H6 are reported before and after matching on cell count (or on a toxicity covariate), and the count-only baseline is shown in every figure.

### 3.3 Data (all public; verified in this session)

| Role | Dataset | What it gives | Size on disk for this project |
|---|---|---|---|
| Atlas and source line | JUMP cpg0016 (U2OS, 10 uM, 48 h; 12 sites; CC0) | well-level CellProfiler profiles and consensus profiles for 115,796 compounds; JUMP-Target-2 plates at every site give the site-effect control | per-plate parquet, a few GB for the compounds needed |
| Clean two-line contrast | cpg0000 pilot (A549 and U2OS, same lab) | 302 compounds, 160 CRISPR genes, 175 ORFs; two time points each; CellProfiler and DeepProfiler well profiles on GitHub | under 1 GB |
| Second line, dose axis | LINCS Cell Painting (A549, 6 doses, 5 replicates, 48 h, CC0) | 1,571 compounds; 1,163 shared with JUMP [checked] | under 1 GB |
| Third line, dose axis, genetics | RxRx3-core (HUVEC, non-commercial licence) | 1,674 compounds x 8 doses and 736 CRISPR genes, with OpenPhenom embeddings; 1,294 compounds and 557 genes shared with JUMP [checked] | 532 MB embeddings + 20 MB metadata |
| Fourth line, multi-site | EU-OPENSCREEN bioactives cpg0036 (HepG2 at 4 sites, U2OS at 1 site, 10 uM, 24 h) | 2,464 compounds; Zenodo processed profiles | under 1 GB |
| Disease-relevant primary cells (stretch) | OASIS hepatocyte set (Cell Systems 2026) | 1,085 compounds x 8 doses; availability to confirm | |
| Context covariates | DepMap/CCLE expression for U2OS, A549, HepG2, MCF7 (HUVEC from GTEx or ENCODE) | basal expression of targets, as in Prophet | small |

Everything in the pre-internship phase runs on well-level profiles and released embeddings. No image processing is needed until the internship, when the lab's GPUs allow DINOv2 features and image decoding.

### 3.4 Design

1. **Harmonise.** Build one table of (compound or gene, cell line, dataset, dose, time, well-level profile, cell count). Match compounds by InChIKey connectivity layer (already done for the overlaps above). Anchor the cross-dataset comparison at 10 uM, the common dose, and use LINCS and RxRx3 dose series to test dose sensitivity.
2. **Normalise within context.** Per plate, centre and whiten on DMSO wells, then inverse-normal transform (the Sanchez 2026 recipe), so that every profile is a displacement from that context's own controls. Compare CellProfiler features with released deep embeddings; where feature spaces differ across datasets (RxRx3 OpenPhenom versus CellProfiler), work in a shared space learned on the shared compounds with cross-validation over compounds.
3. **Ceilings.** Within-line replicate ceiling (how well one replicate predicts another), and cross-line transfer ceiling (how well a perfect copy of the source-line consensus predicts the target), both noise-corrected. These two numbers per perturbation class are the paper's first result.
4. **Baselines, in order.** Predict no effect; predict the target line's mean active profile; copy the source signature after per-line normalisation; linear map fitted on shared compounds (ridge or CCA, cross-validated over scaffold-grouped compounds); cell-count-only predictor.
5. **Models.** Phase 1: the generic/specific decomposition and weighted transfer from the Virtual Cell Challenge code, adapted to profiles. Phase 2 (internship): a context-conditioned neural optimal transport or flow-matching model in embedding space, conditioned on perturbation (Morgan fingerprint, or ESM-2/Geneformer for genes) and on context (the target line's DMSO embedding distribution plus CCLE expression), trained leave-one-line-out; optional decoder to images with the lab's diffusion tools so predictions can be inspected.
6. **Evaluation.** Leave-one-line-out and leave-one-dataset-out; retrieval (mAP, R@k as in Avité 2026) and calibrated regression metrics (weighted R2-delta, following Miller et al. 2026), always reported next to the ceilings; bootstrap over compounds, with scaffold blocks so that near-identical molecules do not inflate the intervals.
7. **Uncertainty.** Source-line disagreement and split-conformal intervals calibrated on held-out compounds within the source lines, then tested for coverage on the held-out line (the same protocol Matin used for cohort shift in the CRC and deconvolution projects).
8. **Biology.** Group transfer by mechanism-of-action class and by target expression in the target line; show that non-transferring compounds are enriched for targets not expressed in the target line (this is the biological payoff and the figure a professor will remember).
9. **Prospective validation (to propose, not to do alone).** Select 20 compounds predicted to produce a specific phenotype in a line not yet screened, and 20 predicted not to transfer, and propose a one-plate Cell Painting experiment on the BioPhenics platform at Institut Curie (Elaine Del Nery, his long-time collaborator). A computational prediction that is tested at the bench is what turns a workshop paper into a journal paper.

### 3.5 Expected outputs

- Figure 1: replicate ceiling, transfer ceiling and model performance per perturbation class across four cell lines.
- Figure 2: site effect versus line effect (same compounds, same line, 12 sites, against same compounds, two lines, one lab).
- Figure 3: which mechanisms transfer, and the dependence on target expression.
- Figure 4: selective prediction and conformal coverage on the held-out line.
- A released table: for every JUMP compound, predicted activity and signature in A549, HUVEC and HepG2 with a confidence score (the "transferability map" of the atlas).
- A preprint by late February 2027 (pre-internship, your name first), then the internship extends it with the deep model, genetic perturbations and image decoding, with Genovesio as senior author if he takes you.

### 3.6 Why this is not something an AI builds in a day

The code is the easy part. The judgement calls are: deciding what "the same effect" means across feature spaces that are not aligned; choosing the normalisation so that line effects are not erased or inflated; separating site from line with the right control sets; handling dose and time mismatches without cherry-picking; interpreting which mechanisms transfer and checking that story against target expression and against known pharmacology; and designing a prospective experiment that could falsify the prediction. Each of these is a place where a careless pipeline gives a confident wrong answer, and where the reasoning has to be defended in person.

## 4. Fit with your goals

- **AI-heavy and MVA/IASD credible:** optimal transport and flow matching conditioned on two modalities, conformal prediction under distribution shift, representation alignment across feature spaces, evaluation theory (ceilings, calibrated metrics). The project is readable by an ML admissions committee without any biology.
- **Industrial and startup value:** the deliverable is exactly what a pharma informatics group or a phenomics company needs: a validated rule for when a public atlas can be ported to a client's cell model, with confidence. Recursion's business is multi-context phenomics; Iktos is his partner. A "transferability score" is a product.
- **Continuity:** your Virtual Cell Challenge repository already contains the decomposition, the two ceilings, the leave-one-context-out protocol and the uncertainty score. The proposal says: "I did this for transcriptomes; here is the imaging version, on your atlas."

## 5. Timeline

| When | What |
|---|---|
| 18 Oct to 5 Nov 2026 | Finish the Virtual Cell Challenge entry (deadline 5 Nov). Do not start the new project before then. |
| 6 Nov to 15 Dec | Phase 1 pilot: download cpg0000 profiles, LINCS profiles, RxRx3-core embeddings, JUMP consensus profiles and JUMP-Target-2 plates across sites; build the harmonised table; compute ceilings, naive transfer, linear map, cell-count baseline on the 632 three-way compounds and the pilot. Pre-register hypotheses before computing results. Target: Figures 1 and 2 in draft. |
| When his subjects are posted (expected late Nov to Dec) | Apply to the closest subject through the official channel as he asked. Attach a two-page proposal (this plan compressed) and one preliminary figure. Ask for a 20-minute call. |
| Dec to Feb 2027 | Complete Phase 1 (mechanism analysis, uncertainty, genetic perturbations with RxRx3-core), write the preprint, release the repository and the transferability table. |
| Apr to Sep 2027 (internship) | Phase 2: context-conditioned transport model, DINOv2 features on lab GPUs, image decoder, prospective validation with Curie if he agrees. |

## 6. The strict-professor interrogation

Q1. Why morphology and not transcriptomics, where cross-line data are abundant?
Because morphology is the modality run at atlas scale in industry, its cross-line behaviour is undocumented beyond two descriptive preprints, and because the two modalities are complementary (Way et al. 2022). I use transcriptomics as a covariate (target expression), not as a competitor.

Q2. Cell-line dependence of Cell Painting is known (Lejal 2024, Wolff 2024). What is new?
They showed baselines differ and reported one descriptive pairing rate (about 26% of active compounds pair across HepG2 and U2OS). Nobody measured the conserved fraction of the *displacement* against replicate ceilings, nobody decomposed it by mechanism or target expression, nobody tried to predict it, and nobody attached calibrated uncertainty. The question moves from "are they different" to "which part is predictable and how do we know".

Q3. Your datasets differ in lab, microscope, dyes, feature extractor, dose and time. How can you call the difference "cell line"?
I cannot from JUMP versus LINCS versus RxRx3 alone, and I will not claim it. The cpg0000 pilot has both lines in one lab with one protocol, and JUMP-Target-2 has one line across 12 labs. Those two give the clean estimates of line effect and site effect (H3). The multi-dataset comparison is then used for prediction, where the question is practical: given the data that exist, how well can the response in a new context be predicted, and how much of the failure is explained by protocol versus biology.

Q4. Feature spaces are not comparable (CellProfiler versus OpenPhenom embeddings).
Alignment is learned on shared compounds under cross-validation over scaffold-grouped compounds, and the within-line replicate ceiling is computed in each native space. Where possible, the same extractor is run on both (pilot has CellProfiler and DeepProfiler for both lines; during the internship DINOv2 can be run on all images).

Q5. 632 compounds is a small training set for a deep model.
The transport model is trained on well-level points (thousands per line), and the conditioning is by fingerprint, so the chemical space is wider than the shared set. If linear maps match the deep model, that is a result and I will say so; it is the position his own ICML 2026 paper takes.

Q6. Only cancer lines and HUVEC. How does this speak to disease-relevant cells?
HepG2 (EU-OS) and, if accessible, primary hepatocytes (OASIS) extend the panel to liver biology, and HUVEC is non-cancer. The prospective validation proposal targets a line chosen with the lab.

Q7. Dose: JUMP is one dose. Why is a 10 uM signature comparable to a dose series?
I anchor at the shared 10 uM, and use the LINCS and RxRx3 series to measure how much apparent non-transfer is a dose-potency shift (same direction, different magnitude) rather than a different response. That is itself a finding.

Q8. Time: 24 h versus 48 h.
The pilot has both time points for both lines, so the time effect is measured directly and reported alongside the line effect.

Q9. Isn't this just Prophet?
Prophet predicts scalar outcomes for unseen cell states using CCLE expression; its Cell Painting data are JUMP, one line, so it never tested morphology transfer across lines. I borrow its idea of a basal-expression context and test it where it was not tested.

Q10. What if nothing transfers?
Then the paper shows, with ceilings, that an atlas in one line does not port, by how much, and for which classes, and that per-line screening is unavoidable. That is a negative result with a direct cost implication, in the style of his group's ICML 2026 paper.

Q11. What if almost everything transfers?
Then the released transferability table lets any group use JUMP for their line with confidence, and the interesting residue is the minority that does not, which should be enriched for unexpressed targets.

Q12. Leakage: shared compounds used both to align spaces and to evaluate.
Nested cross-validation over compounds with scaffold blocks; the held-out line is never used for any fitting; conformal calibration uses only source lines.

Q13. Unit of analysis and independence.
Compound (or gene). Wells are replicates. Confidence intervals by bootstrap over compounds, blocked by scaffold.

Q14. What is the cell-count control, concretely?
Match treated wells across lines on cell count quantile and recompute every metric; report a count-only predictor as a baseline line in each figure; stratify transfer by cytotoxicity (Seal 2026; Svatko 2026).

Q15. Why should the Genovesio lab, rather than Broad, do this?
Because it extends their conditional transport framework by the axis their own paper lists next, it uses their JUMP preprocessing, and because the prospective validation can run at their collaborator's platform in Paris.

Q16. Why you?
Because the framework (decomposition, ceilings, leave-one-context-out, disagreement-based uncertainty, conformal coverage under shift) is already built and public in your three repositories, and the preliminary figure will exist before the application.

Q17. What is the biological claim at the end?
A measured statement of the form: for mechanism class X, Y% of the morphological response is context-invariant; for compounds whose target is not expressed in the target line, transfer collapses to Z%. That is a statement about cells, not about models.

Q18. Publication realism.
Phase 1 alone: a solid bioRxiv preprint and a strong workshop paper (ICML or NeurIPS workshop in the lab's style, or MICCAI). With Phase 2 and bench validation: a Nature Methods or Nature Communications level manuscript is plausible; Communications Biology or PLoS Computational Biology are realistic.

## 7. Plan B (if he posts a subject on structure to phenotype)

Apply to it and propose, inside it, the scaffold-split and activity-cliff evaluation with conformal uncertainty: hold out Bemis-Murcko scaffolds, measure whether the model anticipates cliffs identified in Sanchez et al. 2026, and add an abstention score. It is the paper's own future work, so it will be welcome, and it keeps your signature (honest splits, calibrated confidence).

## 8. Immediate next steps

1. Finish the Virtual Cell Challenge entry by 5 Nov.
2. On 6 Nov, create the repository with a pre-registration file, and start the Phase 1 pilot on the cpg0000 profiles and the 632 three-way compounds.
3. Keep watching for his subject list; apply formally the day it appears, with the two-page version of this plan and one figure.
4. Register for the Virtual Cell Challenge results and the ICLR 2027 / ICML 2027 workshop deadlines, since the lab publishes there.
