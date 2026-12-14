# Common-window standardization and biological-support thresholds alter apparent cross-study recurrence of low-abundance 16S rRNA sequences

**Authors:** Ziwei Tao^a,*, Jian Xie^a, Fan Yang^b

^a Guangxi University of Science and Technology, Guangxi Colleges and Universities Key Laboratory of Intelligent Computing and Distributed Information Processing, Liuzhou 545006, Guangxi, P.R. China

^b Zhejiang University of Water Resources and Electric Power, Hangzhou 310018, Zhejiang, P.R. China

**Corresponding author:** Ziwei Tao, taozw@gxust.edu.cn, ORCID 0000-0003-0310-748X.

## Abstract

Cross-study sharing of 16S rRNA sequences is frequently used to prioritize microbial candidates, yet apparent recurrence depends on sequence identity, the observable sequence window, study independence and sample support. We evaluated these dependencies in 45 public maize (*Zea mays*), rice (*Oryza sativa*) and wheat (*Triticum aestivum*) rhizosphere projects (315,681 nonzero amplicon sequence variant records; 290,616 unique original sequences) and four additional projects reprocessed from raw reads with complete DADA2 workflows (189 runs; 157 BioSamples). Raw-ASV filtering and common-window standardization were treated as separate mapping branches that redefined the comparison unit and recomputed project and sample support. Design-matched null models and multiple-testing correction left no statistically supported candidate. Four exploratory sequences were retained for raw-read evaluation. Three external projects passed sequencing-quality gates; a fourth contained 33 runs associated with one BioSample and served only as technical sensitivity. Prior and newly generated evidence were reported separately. One sequence met the prespecified recurrence rule: five projects, 17 BioSamples and four projects with repeated BioSamples. Two sequences showed broader detection but insufficient project-level repetition, and one was not recovered. Candidate abundance remained below 0.052% of non-chimeric reads. For the primary sequence, the number of projects with repeated BioSamples fell from four to zero as the minimum positive count increased from one to five reads. Cross-study recurrence is therefore conditional on sequence mapping, biological-support units and read thresholds; abundance and ecological meaning require separate evidence.

**Keywords:** 16S rRNA; Amplicon sequence variants; Bioinformatic standardization; Reproducibility; Low-abundance bacteria; Rhizosphere

## 1. Introduction

Cross-study synthesis of rhizosphere amplicon data is used to identify widely distributed bacteria, prioritize cultivation targets and test whether a taxon represents a putative core microbiome (Peiffer et al., 2013; Banerjee et al., 2018; Ding et al., 2019; Brunel et al., 2020; Xiong et al., 2021). These applications require more than intersecting sequence lists. A sequence is a marker observation whose identity depends on primer placement, read orientation, sequencing errors, trimming, denoising and the portion of the gene that is observed (Tremblay et al., 2015; Callahan et al., 2016; Straub et al., 2020; Abellan-Schneyder et al., 2021; Kang et al., 2021). Two records can therefore describe the same taxonomic lineage while disagreeing at the nucleotide level, or share an exact string while representing different portions of the 16S rRNA gene.

Apparent recurrence also depends on the biological and technical hierarchy of the data. Samples nested within a BioProject are not automatically independent studies. Projects can share teams, field sites, sequencing batches or experimental platforms (Clark et al., 2021). Within a project, multiple sequencing runs may represent one extracted BioSample rather than biological replication. Across projects, the same BioSample may be represented by several runs, and a non-rhizosphere sample may appear in an otherwise rhizosphere project. If these levels are collapsed into a single count of sequences or runs, technical observations can be presented as independent support.

Rare-sequence detection adds a further source of instability (Pedros-Alio, 2012; Lynch and Neufeld, 2015). Low counts are sensitive to sequencing depth, primer mismatch and denoising decisions (Reitmeier et al., 2021; Haider et al., 2024). Recent work has shown that core-microbiome assignments change with prevalence threshold, taxonomic rank and study coverage (Custer et al., 2023), while complete reprocessing can recover sequences missed by comparisons of original ASV tables. These observations pose a methodological question: which apparent cross-study recurrence signals persist when sequence comparability, project design, sample replication, multiple testing and minimum-read rules are represented explicitly?

We use a two-stage public-data design to evaluate this question. First, a 45-project cereal rhizosphere benchmark compares raw-ASV identity with a common-window sequence identity defined by mapping all fully covered records to region-specific reference windows. The two branches are analyzed separately because common-window mapping changes the comparison unit and may merge or split identities; it is not a one-way cleaning step. Both branches incorporate design independence, within-project sample support, two design-matched null models and multiple-testing correction.

Second, four additional public projects are reprocessed from raw paired-end reads with complete DADA2 workflows. This stage evaluates how primer trimming, read truncation, merging, chimera removal, final-read retention and BioSample identity determine the support that can be attributed to each candidate. One project contains 33 runs associated with a single BioSample and provides a direct technical-sensitivity control. We report prior exact-support records separately from new project evidence and compare project-level replication across minimum positive-read thresholds.

The aim is not to establish a universal rhizosphere core or to infer persistence, habitat preference or biogeochemical function from sequence occurrence. Instead, we identify which conclusions remain stable when the observed sequence window and the unit of biological support are explicitly defined, and we specify the evidence that must be reported before a recurring marker sequence is used as an ecological priority.

[Figure 1 near here]

## 2. Materials and methods

### 2.1. Discovery corpus and sequence-quality basis

The discovery set contained 45 uniformly reprocessed public maize (*Zea mays* L.), rice (*Oryza sativa* L.) and wheat (*Triticum aestivum* L.) rhizosphere-soil 16S projects. The 45 projects contributed 315,681 nonzero ASV records and 290,616 unique original sequences. Projects entered the benchmark after project-level checks of marker identity, quality-score encoding, read-length compatibility, pairing integrity, merging, post-chimera read retention and taxonomic assignment. The checks distinguished usable 16S data from qualitatively normal but misplaced marker genes, placeholder quality scores, reads extending beyond the measured amplicon and broken pairing.

Three primer-region domains were analyzed separately: V4 with 515F/806R, V3-V4 exact-pair records and V3-V4 expanded records. Primer evidence was assigned from raw-read primer hits, processing records and reference mapping. Region-specific SILVA 138.2 references were used to orient sequences and define common windows of 242 bp for V4, 410 bp for V3-V4 exact-pair and 407 bp for V3-V4 expanded (Quast et al., 2013). DADA2 was used to infer ASVs after primer trimming and project-specific truncation (Callahan et al., 2016). Sequences were retained as exact original ASVs only when they had the expected length and orientation for their domain. The discovery branch therefore represents sequence identity as returned by the project-level denoising workflow, before cross-project window harmonization.

### 2.2. Raw-ASV and standardized-window branches

The raw-ASV branch began with the project ASV matrix. Exact sharing in at least two, three, five and ten projects produced 13,863, 4,941, 1,534 and 82 sequences, respectively. Evidence thresholds were applied hierarchically to the exact sequence string: at least three projects, support from at least three study-design clusters and at least two positive samples in each supporting project. Study-design clusters were defined from location, year, crop or cultivar, treatment structure and research team, not from BioProject accession or sequencing manufacturer.

Common-window standardization was a separate mapping analysis of sequence comparability. All project ASV records were oriented and mapped to the region-specific SILVA window when complete, indel-free coverage was available. Records lacking complete window coverage were excluded rather than padded. Identical standardized windows were collapsed to one sequence identity, and project, cluster and within-project sample support were then recomputed from the mapped records. The standardized pool was therefore not obtained by filtering the raw-ASV sample-supported pool. A longer original sequence can represent more than one observable window, and different original ASVs can map to the same standardized window. The raw-ASV and common-window branches are shown as parallel branches in Figure 1 for this reason.

### 2.3. Design-matched null models and multiple testing

For standardized sequence s in project j, X(s,j) was the number of positive samples and S was set to 2. The observed statistic was K(s), the number of projects with X(s,j) at least S. Null A held the total number of positive samples for s fixed and reallocated them among projects using weights of project sample size multiplied by median sequencing depth. Null B held each project's support spectrum and zero proportion fixed and permuted the sequence identities to which those counts were assigned. Project identity, sample size, median depth and study-design membership were retained under both nulls.

Final p values used the corresponding Poisson-binomial distributions. Five hundred fixed-seed multinomial trajectories for Null A and 200 fixed-seed permutations for Null B were retained as numerical audits. The combined statistic was the maximum of the Null A and Null B p values. Benjamini-Hochberg correction used q not greater than 0.10, and Benjamini-Yekutieli correction used q not greater than 0.05. The correction family contained every standardized sequence entering recurrence testing in that domain, not only sequences surviving an earlier null.

No sequence met all corrected criteria. Four expanded-domain sequences remained before correction and were selected before external reprocessing as exploratory candidates for raw-read, ASV and abundance evaluation. This designation was intentionally separate from a statistically corrected recurrence claim. A semi-synthetic known-truth simulation included orientation reversal, 3-8 bp window truncation, same-cluster duplicate projects, variation in samples per project and shared prevalence, sequencing-depth scenarios and 20-40% primer dropout. The complete gate had 53.1% sensitivity and no false positives in the primary simulated scenario, with low power at shallow depth and under primer dropout. This result describes the simulation scenarios only and does not guarantee the absence of false positives in real sequencing data.

### 2.4. Complete reprocessing and BioSample-aware support

Four additional public projects were assembled from the candidate-search audit: PRJNA1512464, PRJNA1410387, PRJNA1294414 and PRJNA1499978. The set was not selected as a result-blind random sample. Primer compatibility, sample type, metadata availability and, for some projects, prior low-read candidate signals influenced selection. The four projects provide confirmation and expansion of observed detections, not an unbiased estimate of candidate prevalence. The set contained 189 16S runs and 157 distinct BioSamples. PRJNA1512464, PRJNA1410387 and PRJNA1499978 had one BioSample per run. All 33 PRJNA1294414 runs were associated with one BioSample accession, SAMN50096470, and were treated as sequencing observations rather than independent biological replicates.

Primer sequences were verified on local reads before full processing. PRJNA1512464, PRJNA1410387 and PRJNA1499978 used V3-V4 338F/806R; PRJNA1294414 used V3-V4 341F/805R. Primers and 5-prime overhangs were removed with cutadapt 5.2 (Martin, 2011). Read pairs were filtered and denoised with DADA2 1.38.0 using sample-wise inference without pooling, then merged with a minimum overlap of 12 bp and at most two mismatches (Callahan et al., 2016). Chimeras were removed with removeBimeraDenovo using method set to pooled, applied separately to each run sequence table. For PRJNA1294414, this meant separate chimera calls across 33 technical runs associated with the same BioSample accession.

Project-specific settings were selected from measured trimmed-read lengths and pilot merging. PRJNA1512464 used truncLen 270/250 with a matched V3-V4 shared error matrix. PRJNA1410387 used truncLen 225/225 after a 215/210 pilot failed the final-retention gate and also used a matched shared error matrix. PRJNA1294414 and PRJNA1499978 used project-specific error learning with truncLen 270/250. PRJNA1410387 contained many singleton ASVs in the pre-chimera table; for this project only, ASVs with total count below five were removed before chimera detection. This step retained 89.62% of pre-chimera reads, and the unfiltered 180,319-ASV table was retained for audit. The threshold did not change the d1918b1795fed4dc result: its single PRJNA1410387-positive sample contained six exact reads in both the pre- and post-chimera tables.

Quality gates required more than 50% cutadapt pair retention, near-complete sample retention, median merged-to-filtered read fraction above 40%, final input-read retention above 30% and a genus assignment rate above 20% among taxonomically characterized ASVs. PRJNA1512464, PRJNA1410387 and PRJNA1499978 passed all gates. PRJNA1294414 passed sequencing and merging but had final input retention of 21.83%; its results were retained only as technical sensitivity.

### 2.5. Candidate matching, abundance and read-threshold sensitivity

The four exploratory 407-bp candidates selected before external reprocessing were matched to each project ASV table before and after chimera removal. Forward and reverse-complement orientations were checked. For 338F/806R projects, the complete 407-bp sequence was compared. For the 341F/805R project, the first three candidate bases were outside the observable amplicon and a 404-bp suffix was compared separately. Exact and 1-2 mismatch classes were recorded independently. Counts were summed from all ASVs in the same mismatch class, and relative abundance used the sample non-chimeric read total as denominator.

Support was reported at three levels: run, BioSample and project. A project-level repeat required at least two positive BioSamples. The primary recurrence criterion required exact detection in at least three independent rhizosphere projects and at least two positive BioSamples in each of at least three of those projects. Prior exact-support records from earlier raw-read scans or assembled sequence evidence were identified separately from counts generated by the four completed DADA2 analyses. Strict rhizosphere support excluded non-rhizosphere samples even when they belonged to the same project. PRJNA1294414 could not satisfy a project-level threshold because all runs shared one BioSample accession.

Low-count robustness was evaluated with saved count tables by raising the minimum number of exact positive reads per BioSample from one to two, three, five and ten. For each threshold and candidate, we counted projects with at least two remaining positive BioSamples. The denominator of independent eligible samples was retained so that increasing stringency removed positive observations rather than shrinking the project set.

### 2.6. Taxonomic and environmental context

A union taxonomy data set was constructed from the post-chimera ASV tables of all four projects. The 30,004 most abundant union ASVs plus the four exploratory candidates were classified against the SILVA 138.2 V3-V4 reference with DADA2 assignTaxonomy using minBoot 50. This abundance-bounded set covered 93.93% of reads across the four projects. Unclassified or lower-abundance ASVs remained explicitly unassigned; the analysis was not presented as complete classification of every union ASV.

Existing sample-level environmental analyses were used only as context. PRJNA782652 supplied sample pH for exact-positive contexts. PRJNA1542220 supplied an independent pH by nitrogen experiment with 22 rice-rhizosphere samples. PRJDB19884 supplied 24 rice-rhizosphere samples with sample pH and total nitrogen and was used to test community-level pH and nitrogen associations in an independent V4 data set. These data were not merged with the four-project candidate tables because primer domains, covariates and study designs differed.

### 2.7. Accession numbers and reproducibility

The 45 discovery-set BioProject accessions are PRJDB20184, PRJEB21590, PRJEB21600, PRJEB45605, PRJEB6400, PRJNA1037063, PRJNA1101437, PRJNA1136486, PRJNA1146338, PRJNA1157226, PRJNA1169405, PRJNA1189047, PRJNA1261944, PRJNA1282585, PRJNA1301106, PRJNA1334676, PRJNA1476760, PRJNA1479906, PRJNA401395, PRJNA454003, PRJNA506457, PRJNA509515, PRJNA548437, PRJNA554261, PRJNA578725, PRJNA593708, PRJNA596848, PRJNA601112, PRJNA607209, PRJNA608090, PRJNA611687, PRJNA633917, PRJNA661129, PRJNA662201, PRJNA665860, PRJNA715843, PRJNA753114, PRJNA771711, PRJNA771712, PRJNA781096, PRJNA816337, PRJNA858795, PRJNA874674, PRJNA967263 and PRJNA996548. Complete DADA2 validation used PRJNA1512464, PRJNA1410387, PRJNA1294414 and PRJNA1499978. Environmental context used PRJNA782652, PRJNA1542220 and PRJDB19884.

All candidate calls were generated from saved ASV matrices, complete read-tracking tables and project quality-control files. Cutadapt reports, filtered-read counts, merged-read counts, chimera-retention fractions and final read retention were retained per run. Candidate matching was repeated before and after chimera removal so that sequences removed by chimera detection were distinguished from sequences never recovered. The summary source tables and the candidate-by-project evidence table are provided in the Supporting Information.

## 3. Results

### 3.1. Sequence identity and observable windows changed the candidate set

Naive exact sharing created thousands of apparent ASVs. In the V4, V3-V4 exact-pair and V3-V4 expanded domains, requiring an exact original sequence in at least three projects produced 4,351, 134 and 562 candidates. Requiring at least three study-design clusters reduced these to 3,100, 39 and 358. Requiring at least two samples in each project left 1,598, 18 and 169, a combined raw-ASV branch of 1,785 sequences.

Common-window standardization produced a different branch. It redefined the comparison unit and recomputed project and sample support from all fully covered, oriented ASV records. After identical standardized windows were collapsed and support was recounted, 1,816, 73 and 590 standardized sequences entered the three domains, a combined branch of 2,479 sequences (Figure 1). The increase in the expanded-domain count relative to the 169 raw-ASV candidates does not indicate a failure of filtering: the branches begin from different record definitions, and standardization can merge or retain windows that raw ASV identity separates. Reporting only one branch, or depicting standardization as a monotonic filter, would therefore misrepresent how the candidate population was formed.

### 3.2. Statistical recurrence and exploratory candidates were separate evidence states

Within the standardized-window branch, Null A retained zero V4 candidates, zero V3-V4 exact-pair candidates and four V3-V4 expanded candidates. Null B did not remove those four expanded-domain candidates, but the Benjamini-Hochberg and Benjamini-Yekutieli procedures removed all four from the corrected recurrence set. The discovery corpus therefore did not provide a sequence meeting all statistical recurrence criteria.

The four expanded-domain sequences were retained as explicit exploratory candidates because a corrected statistical result and a testable exact sequence are different objects. They were selected before external reprocessing and carried into raw-read, ASV, abundance and threshold-sensitivity analyses. They were not described as meeting corrected recurrence. This separation provides a reproducible boundary between discovery, candidate prioritization and new evidence.

### 3.3. Complete reprocessing separated biological samples from technical runs

The four external projects retained all requested samples through primer trimming and filtering. PRJNA1512464 retained 78.35% of input reads after filtering, PRJNA1410387 84.96%, PRJNA1294414 62.31% and PRJNA1499978 83.94%. Final post-chimera tables contained 83,816, 22,102, 13,139 and 8,560 ASVs, respectively (Table 1 at end).

The quality gates produced three primary validation projects and one technical-sensitivity project. PRJNA1512464, PRJNA1410387 and PRJNA1499978 had median merged-to-filtered fractions of 66.61%, 71.83% and 78.50%, and final input retentions of 47.60%, 49.83% and 64.51% (Table 1). PRJNA1294414 had 33 runs associated with one BioSample accession, merge fractions ranging from 3.20% to 66.23% and final input retention of 21.83%. It demonstrated that run count, BioSample count and project count are not interchangeable. Its sequence results were therefore used only to test technical recovery of a 404-bp observable suffix.

The complete DADA2 tables also showed how preprocessing choices affect what can be counted. PRJNA1410387 required a project-specific minimum total count of five before chimera detection because its pre-chimera table contained many singletons. The rule retained 89.62% of pre-chimera reads and did not change the single d1918b1795fed4dc detection, which contained six exact reads before and after chimera removal. Keeping both the unfiltered and filtered audits allowed the effect of this step to be evaluated rather than inferred from final ASV counts alone.

[Figure 2 near here]

### 3.4. Prior and new evidence combined differently for each candidate

Exact candidate recovery differed among the four sequences. In PRJNA1512464, ab7b614ee54e5a82 occurred in seven BioSamples and 74 reads, 75f589d1c98e96ac in three BioSamples and 12 reads, and d1918b1795fed4dc in one BioSample. PRJNA1410387 contained one exact-positive BioSample for d1918b1795fed4dc. PRJNA1499978 contributed one exact-positive BioSample for d1918b1795fed4dc, but the sample was non-rhizosphere and was excluded from strict rhizosphere support. PRJNA1294414 yielded a 404-bp technical signal for 75f589d1c98e96ac in 54 reads from one BioSample across runs; it was not counted as independent biological replication. 36cbb340d202d9c6 was not recovered by the external projects.

When prior exact-support records and newly processed independent samples were combined under the strict rhizosphere rule, 75f589d1c98e96ac occurred in 17 BioSamples from five projects and had at least two positive BioSamples in four projects (Table 2 at end). It was the only candidate to meet the primary recurrence criterion. d1918b1795fed4dc was detected in seven rhizosphere BioSamples from five projects, but only two projects contributed multiple positive samples. ab7b614ee54e5a82 was detected in 10 BioSamples from four projects, but multiple positives occurred in only one project. 36cbb340d202d9c6 was not recovered.

The full candidate-by-project evidence table separates source type, positive per eligible samples, matching window, BioSample identity and inclusion in the primary criterion. This layout prevents five-project detection from being reported as five-project replication and prevents 33 technical runs from being interpreted as 33 independent samples. It also shows why candidate counts cannot be reduced to a single number without losing the distinction between new evidence, prior support and technical observation.

### 3.5. Recurrence was sparse and sensitive to minimum positive reads

All exact-positive samples from the primary validation projects had low candidate relative abundance. Within-sample exact relative abundance was 0.0117-0.0510% for d1918b1795fed4dc, 0.0123-0.0493% for ab7b614ee54e5a82 and 0.0107-0.0129% for 75f589d1c98e96ac. The isolated 404-bp technical signal in PRJNA1294414 was 0.1442%. No candidate became a dominant member of these samples (Figure 3).

The 75f589d1c98e96ac detections in PRJNA1512464 comprised 3, 4 and 5 exact reads in three BioSamples. Across all combined evidence, the number of projects with at least two positive BioSamples was four when any exact read was accepted, two when the minimum was two or three reads and zero when the minimum was five or ten reads (Table 3 at end). For d1918b1795fed4dc, the corresponding count was two at one read and one at two or more reads. ab7b614ee54e5a82 retained one repeated project at all tested read thresholds, and 36cbb340d202d9c6 had none. The primary statistical candidate result was therefore conditional on single-read exact detections in prior projects, whereas within-project repetition for ab7b614ee54e5a82 was stable across thresholds.

The public metadata did not provide extraction blanks, PCR-negative controls or complete batch records for the validation projects. Low-level contamination and index hopping therefore remain possible. The candidate counts are detection evidence and are not treated as validated true presences. In the simulation, no false positives were observed under the modeled scenario; this does not establish a zero false-positive rate for real sequencing data.

### 3.6. Abundance and environmental context did not follow from recurrence

The available covariate data were insufficient to establish candidate-specific environmental associations. Exact-positive samples with pH measurements spanned 5.2-6.8 and included rice-field and upland-crop contexts. These values are descriptive contexts, not a replicated candidate-level gradient. The independent 22-sample pH by nitrogen experiment contained none of the four candidates at zero, one or two mismatches, so it could not estimate their pH or nitrogen responses. In the independent 24-sample V4 rice-rhizosphere data set, pH was associated with overall community composition, but total nitrogen, treatment and the pH-by-nitrogen interaction did not receive robust support. Those V4 samples could not test the full 407-bp candidates.

The abundance-bounded taxonomy covered 93.93% of reads in the validation projects. 75f589d1c98e96ac was assigned to Nitrospirota class 4-29-1, with no family or genus assignment above threshold. ab7b614ee54e5a82 and 36cbb340d202d9c6 were placed in Fibrobacterota, Fibrobacteraceae and the SILVA label possible genus 04. d1918b1795fed4dc was assigned to Bacteroidota, Chitinophagaceae and Lacibacter. These assignments distinguish broad lineages but do not identify species, strains, activity or biogeochemical function. Figure 4 summarizes the resulting evidence states and shows why recurrence, measured abundance, environmental response and taxonomic resolution must be reported separately.

[Figure 4 near here]

## 4. Discussion

### 4.1. Common-window standardization is a change of identity, not a cleaning filter

The first methodological result is that apparent cross-study recurrence depends strongly on how the sequence object is defined. The raw-ASV branch retained original denoised identities and produced 1,785 candidates after design and sample-support rules. The common-window branch mapped every fully covered record to a shared reference window and produced 2,479 candidates. The larger number is not evidence that mapping performed worse. Common-window mapping changes the representation of the sequence: different original ASVs can collapse to one observable window, while one longer record can contribute to more than one regional comparison. Once identities are collapsed, project and sample support must be recomputed because the unit of analysis has changed.

This distinction has practical consequences for meta-analysis and public-data reuse. A pipeline that intersects original ASV strings asks whether independent denoising runs produced identical full calls. A pipeline that maps to a common window asks whether the compared samples contain the same observable sequence tract, regardless of differences outside that tract. Both questions can be valid, but they estimate different quantities. Reporting only a final candidate count conceals which sequence object was compared and can make standardization appear as a monotonic filtering step. The appropriate workflow is to define each identity rule, analyze the branches separately and reconcile conclusions only after the biological-support rules have been reapplied.

### 4.2. Biological support must be assigned before sequence counts are aggregated

The external projects demonstrate why sample, run and project counts cannot be used interchangeably. Complete reprocessing yielded a large number of runs and ASVs, yet one project contained 33 runs associated with a single BioSample accession. Treating those runs as independent would inflate replication without adding biological information. Conversely, a project that failed the final-retention gate can still reveal a technical signal or expose a sequence-comparison difference, but it should not satisfy a project-level biological criterion. Keeping these roles separate preserves useful information without converting technical observations into support.

The distinction between prior and new evidence is equally consequential. A candidate detected in five projects does not imply five projects of replication unless at least two of those projects contain multiple positive BioSamples. The primary rule was therefore defined at the level of projects and BioSamples. Under this rule, one sequence met the criterion, two had broader occurrence without sufficient project-level repetition and one was not recovered. This heterogeneity is more informative than a binary label applied to all four candidates. It shows that external validation should report the composition of evidence—prior records, newly processed independent samples and technical observations—rather than only an updated total.

Project selection also bounds inference. The four external projects were chosen for primer compatibility, sample type, metadata and, for some projects, prior low-read signals. They test whether selected sequences can be recovered under complete reprocessing; they do not estimate prevalence. Clear reporting of this selection rule prevents a confirmation study from being interpreted as a result-blind external test.

### 4.3. Threshold trajectories reveal what a recurrence claim depends on

Statistical correction and minimum-read rules answer different questions. Correction asks whether project concentration is unusual relative to the design-matched null, while a minimum-read rule asks whether a detection is robust to low-count observations. For 75f589d1c98e96ac, accepting one exact read produced four projects with repeated BioSamples, but requiring five reads produced none. The same sequence was the only candidate to meet the primary rule and the most sensitive to low counts. Reporting only the favorable endpoint would conceal this dependence.

The 75f589d1c98e96ac signal in PRJNA1512464 comprised 3, 4 and 5 reads in three BioSamples. This is an interpretable repeated observation but not evidence of local dominance. By contrast, within-project repetition for ab7b614ee54e5a82 remained present at all tested thresholds, even though its cross-project repetition was limited to one project. The trajectory therefore separates breadth, repeatability and abundance better than a single threshold. We recommend retaining the counts for every positive BioSample, reporting exact positive reads and non-chimeric totals, and presenting project-level replication across prespecified read thresholds.

### 4.4. A reporting framework for sequence-level recurrence

The benchmark and validation stages support a compact evidence-state framework for cross-study marker-gene studies. It has seven reporting layers:

- Sequence layer: define the primer region, orientation, observable window and whether identity is original ASV or standardized window.
- Quality layer: report primer verification, marker identity, truncation, merging, chimera handling, final-read retention and taxonomic assignment.
- Project layer: distinguish independent projects from shared study-design clusters and report project selection rules.
- Biological-support layer: distinguish runs, BioSamples, projects and prior records, and report eligible denominators for strict sample types.
- Statistical layer: define the randomization unit, null models, test statistic, correction family and multiplicity methods.
- Count layer: report exact reads, non-chimeric totals, relative abundance and project-repeat trajectories across minimum-read thresholds.
- Interpretation layer: separate sequence recurrence from strain identity, persistence, habitat preference, function and quantitative core membership.

The framework does not convert low-abundance detection into ecological function. Its value is that it makes the conditions of a recurrence statement explicit and allows later studies to see which part of the evidence chain would be changed by new samples, controls or a different analytical unit. In this study, the framework reduces a superficially uniform candidate list to one sequence meeting the primary recurrence rule, two partial signals with different structures and one non-recovered sequence.

### 4.5. Abundance, habitat and environmental meaning require separate evidence

All candidates remained below 0.052% of non-chimeric reads in primary validation samples. Recurrent low-abundance detection and local quantitative dominance are therefore different axes. A taxon may be repeatedly detected while contributing little to community abundance. Conversely, abundance in a few samples can be high without broad recurrence. Neither observation establishes keystone status, activity or biogeochemical contribution.

The environmental comparisons cannot estimate candidate-specific pH or nitrogen response. Exact-positive samples were sparse and were not selected along a replicated gradient. The independent pH by nitrogen experiment did not contain the candidates, and the V4 community analysis could not test full 407-bp sequences. The accurate conclusion is that the available data are insufficient to establish candidate-specific pH or nitrogen associations. d1918b1795fed4dc also occurred in one non-rhizosphere soil, showing that detection is not confined to the sampled rhizosphere fraction; the design cannot estimate habitat preference because rhizosphere and bulk-soil sampling was neither paired nor balanced.

### 4.6. Implications for microbial systematics and applied microbiology

For systematics and applied microbiology, a recurring 16S sequence is best treated as a marker-defined unit that requires explicit provenance. Exact matching can support targeted follow-up and comparative sequencing, but it does not establish species identity or strain continuity. The candidate taxonomies illustrate this boundary: the primary sequence was resolved only to Nitrospirota class 4-29-1, whereas d1918b1795fed4dc reached a genus-level SILVA label without providing strain-level evidence. Sequence-level reporting should preserve that resolution difference instead of promoting all candidates to equivalent taxonomic or ecological claims.

Routine adoption would be straightforward. A study reporting cross-project recurrence could provide two complementary sequence branches when reference windows are available, a project-by-BioSample evidence table, raw-read sensitivity trajectories and a clear flag for technical runs or unpaired sample types. These elements are especially relevant to public-data synthesis because raw reads and metadata are reusable, while the provenance needed to interpret replication is often incomplete. Reporting the gaps is part of the result.

### 4.7. Limitations

The 45 discovery projects are a convenience sample of public data. The four validation projects were selected through a candidate-focused audit rather than a result-blind random process, and some had prior low-read candidate signals. They do not estimate candidate prevalence. PRJNA1294414 contained one BioSample across 33 runs and failed the final-retention gate. PRJNA1512464 and PRJNA1410387 produced high ASV counts from binned-base quality data, so their ASV richness should not be compared directly with smaller projects. PRJNA1410387 required a minimum total-count threshold of five before chimera detection, although that threshold retained 89.62% of reads and did not alter its single d1918b1795fed4dc detection.

Taxonomy was abundance-bounded and covered 93.93% of validation reads, not every union ASV. Exact matching establishes marker-sequence detection, not strain identity, viability or function. Primer regions differed between the 341F/805R technical project and the 338F/806R validation projects. Public metadata did not include extraction blanks, PCR-negative controls or complete batch information. Low-level contamination, index hopping and shared experimental infrastructure therefore cannot be excluded by sequence recurrence alone, and single-read detections make the primary result threshold-sensitive.

## 5. Conclusions

Cross-study 16S recurrence is not a property of a sequence string alone. It depends on whether identity is defined by raw ASVs or a common observable window, which projects are independent, which runs represent distinct BioSamples, whether new evidence is separated from prior support and how low-read detections are handled. Across 45 discovery projects and four completely reprocessed external projects, one low-abundance sequence met the primary project-and-BioSample recurrence rule, two showed partial but differently structured evidence and one was not recovered. The methodological result is that recurrence can be made auditable by reporting parallel sequence branches, complete quality control, biological-support denominators and read-threshold trajectories. Abundance, habitat preference, environmental response and function remain separate evidence questions.

## CRediT authorship contribution statement

Fan Yang: Conceptualization. Jian Xie: Data curation. Ziwei Tao: Writing - original draft. All authors contributed to writing - review and editing and approved the final manuscript.

## Funding

This research did not receive any specific grant from funding agencies in the public, commercial or not-for-profit sectors.

## Declaration of competing interest

The authors declare that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.

## Declaration of generative AI and AI-assisted technologies in the manuscript preparation process

During the preparation of this work, the authors used OpenAI Codex to assist with language editing, restructuring and translation. After using this tool, the authors reviewed and edited the content as needed and take full responsibility for the published article.

## Data and code availability

Raw sequencing reads are available from NCBI SRA and ENA under the BioProject accessions listed in the manuscript. Derived summary tables, candidate sample counts, consolidated support classifications, read-threshold trajectories, abundance summaries and quality-control records are provided in the Supporting Information and the accompanying derived-data archive. Analysis and manuscript-reproduction code is available at https://github.com/Taozw410/asv-repro-benchmark.

## Ethics statement

This study reanalyzed public sequencing data and metadata. It did not involve new animal experiments, human participants or identifiable personal information and did not require new ethical approval.

## Acknowledgements

The authors thank the investigators and repositories that generated and maintained the public sequence data analyzed in this study.

## References

Abellan-Schneyder, I., Matchado, M.S., Reitmeier, S., et al., 2021. Primer, pipelines, parameters: issues in 16S rRNA gene sequencing. mSphere 6, e01202-20. https://doi.org/10.1128/msphere.01202-20

Banerjee, S., Schlaeppi, K., van der Heijden, M.G.A., 2018. Keystone taxa as drivers of microbiome structure and functioning. Nat. Rev. Microbiol. 16, 567-576. https://doi.org/10.1038/s41579-018-0024-1

Brunel, C., Pouteau, R., Dawson, W., et al., 2020. Towards unraveling macroecological patterns in rhizosphere microbiomes. Trends Plant Sci. 25, 1017-1029. https://doi.org/10.1016/j.tplants.2020.04.015

Callahan, B.J., McMurdie, P.J., Rosen, M.J., et al., 2016. DADA2: high-resolution sample inference from Illumina amplicon data. Nat. Methods 13, 581-583. https://doi.org/10.1038/nmeth.3869

Clark, D.R., Underwood, G.J., McGenity, T.J., et al., 2021. What drives study-dependent differences in distance-decay relationships of microbial communities? Glob. Ecol. Biogeogr. 30, 811-825. https://doi.org/10.1111/geb.13266

Custer, G.F., Gans, M., van Diepen, L.T.A., et al., 2023. Comparative analysis of core microbiome assignments: implications for ecological synthesis. mSystems 8, e01066-22. https://doi.org/10.1128/msystems.01066-22

Ding, L.J., Cui, H.L., Nie, S.A., et al., 2019. Microbiomes inhabiting rice roots and rhizosphere. FEMS Microbiol. Ecol. 95, fiz040. https://doi.org/10.1093/femsec/fiz040

Haider, D., Hall, M.W., LaRoche, J., et al., 2024. Mock microbial community meta-analysis using different trimming of amplicon read lengths. Environ. Microbiol. 26, e16566. https://doi.org/10.1111/1462-2920.16566

Kang, X., Deng, D.M., Crielaard, W., et al., 2021. Reprocessing 16S rRNA gene amplicon sequencing studies: (meta)data issues, robustness and reproducibility. Front. Cell. Infect. Microbiol. 11, 720637. https://doi.org/10.3389/fcimb.2021.720637

Lynch, M.D.J., Neufeld, J.D., 2015. Ecology and exploration of the rare biosphere. Nat. Rev. Microbiol. 13, 217-229. https://doi.org/10.1038/nrmicro3400

Martin, M., 2011. Cutadapt removes adapter sequences from high-throughput sequencing reads. EMBnet.journal 17, 10-12. https://doi.org/10.14806/ej.17.1.200

Pedros-Alio, C., 2012. The rare bacterial biosphere. Annu. Rev. Mar. Sci. 4, 449-466. https://doi.org/10.1146/annurev-marine-120710-100948

Peiffer, J.A., Spor, A., Koren, O., et al., 2013. Diversity and heritability of the maize rhizosphere microbiome under field conditions. Proc. Natl. Acad. Sci. U.S.A. 110, 6548-6553. https://doi.org/10.1073/pnas.1302837110

Quast, C., Pruesse, E., Yilmaz, P., et al., 2013. The SILVA ribosomal RNA gene database project: improved data processing and web-based tools. Nucleic Acids Res. 41, D590-D596. https://doi.org/10.1093/nar/gks1219

Reitmeier, S., Hitch, T.C.A., Treichel, N.S., et al., 2021. Handling of spurious sequences affects the outcome of high-throughput 16S rRNA gene amplicon profiling. ISME Commun. 1, 31. https://doi.org/10.1038/s43705-021-00033-z

Straub, D., Blackwell, N., Langarica-Fuentes, A., et al., 2020. Interpretations of environmental microbial community studies are biased by the selected 16S rRNA gene amplicon sequencing pipeline. Front. Microbiol. 11, 550420. https://doi.org/10.3389/fmicb.2020.550420

Tremblay, J., Singh, K., Fern, A., et al., 2015. Primer and platform effects on 16S rRNA tag sequencing. Front. Microbiol. 6, 771. https://doi.org/10.3389/fmicb.2015.00771

Xiong, C., Zhu, Y., Wang, J., et al., 2021. Host selection shapes crop microbiome assembly and network complexity. New Phytol. 229, 1091-1104. https://doi.org/10.1111/nph.16890

[Table 1 at end]

[Table 2 at end]

[Table 3 at end]

## Tables

**Table 1.** Quality-control summary for the four completed DADA2 projects. PRJNA1294414 contributed 33 sequencing runs associated with one BioSample accession and failed the final-retention gate; it was used only for technical sensitivity.

| Project | Independent BioSamples | Post-chimera ASVs | Median merged/filtered | Final input retention | Use |
| --- | ---: | ---: | ---: | ---: | --- |
| PRJNA1512464 | 96 | 83,816 | 66.61% | 47.60% | Primary validation |
| PRJNA1410387 | 52 | 22,102 | 71.83% | 49.83% | Primary validation |
| PRJNA1499978 | 8 | 8,560 | 78.50% | 64.51% | Primary validation |
| PRJNA1294414 | 1 | 13,139 | 42.61% | 21.83% | Technical sensitivity |

**Table 2.** Separation of prior exact-support records from the four completed DADA2 analyses. Counts after the project names in the new-data column are positive BioSamples divided by eligible rhizosphere BioSamples. PRJNA1499978 contributed three rhizosphere and five non-rhizosphere BioSamples; its d1918b positive sample was non-rhizosphere. PRJNA1294414 contributed one BioSample across 33 technical runs and was excluded from biological support. The primary criterion required at least three projects, each with at least two positive BioSamples. The six-character labels are display abbreviations of 75f589d1c98e96ac, d1918b1795fed4dc, ab7b614ee54e5a82 and 36cbb340d202d9c6. Project-level evidence is provided in Table S1.

| Candidate | Phylum | Prior exact support | New complete DADA2 evidence | Strict rhizosphere total | Projects with >1 positive BioSample | Primary criterion |
| --- | --- | --- | --- | --- | ---: | --- |
| 75f589 | Nitrospirota | 4 projects / 14 BioSamples | PRJNA1512464: 3/96; PRJNA1410387: 0/52; PRJNA1499978: 0/3 | 5 projects / 17 BioSamples | 4 | Met |
| d1918b | Bacteroidota | 4 projects / 6 BioSamples | PRJNA1512464: 1/96; PRJNA1410387: 1/52; PRJNA1499978: 0/3 rhizosphere | 5 projects / 7 BioSamples | 2 | Not met |
| ab7b61 | Fibrobacterota | 4 projects / 5 BioSamples | PRJNA1512464: 7/96; PRJNA1410387: 0/52; PRJNA1499978: 0/3 | 4 projects / 10 BioSamples | 1 | Not met |
| 36cbb3 | Fibrobacterota | 0 projects / 0 BioSamples | PRJNA1512464: 0/96; PRJNA1410387: 0/52; PRJNA1499978: 0/3 | 0 projects / 0 BioSamples | 0 | Not recovered |

**Table 3.** Number of projects with at least two positive BioSamples after varying the minimum number of exact candidate reads required in each BioSample. Only prior exact-support records and the three primary validation projects were included; PRJNA1294414 was excluded because all runs represented one BioSample accession.

| Candidate | At least 1 read | At least 2 reads | At least 3 reads | At least 5 reads | At least 10 reads |
| --- | ---: | ---: | ---: | ---: | ---: |
| 75f589 | 4 | 2 | 2 | 0 | 0 |
| d1918b | 2 | 1 | 1 | 0 | 0 |
| ab7b61 | 1 | 1 | 1 | 1 | 1 |
| 36cbb3 | 0 | 0 | 0 | 0 | 0 |
