# Validation and replication of published models

Mechanistic models in community ecology and biogeography differ less in
their aims than in the processes they include and the level at which
they represent them (Cabral, Valente & Hartig 2017). A general simulator
invites the claim that it contains the models before it. However,
reproducing a pattern qualitatively is not the same as nesting a model,
since two models can reach the same pattern through different
mechanisms, and a model can contain the structure of another and still
fail to reproduce its results. comdynamite is therefore not an
all-encompassing model. It is a modular framework in the sense of
Cabral, Valente & Hartig (2017), centred on populations and quantitative
genetics in ecological time, with speciation inside a competitive
metacommunity and an inference layer with known truth. This article
summarises what happened when we tried to reproduce six published models
with it, and the [technical
appendix](https://provetelab.org/comdynamite/articles/replication-appendix.md)
gives the translation, the criteria, and the results of each one.

The logic was the same in every replication. We first translated the
published model into the arguments of the package, from the article, its
supplement, and its archived code whenever there was one. We then fixed
the criteria of success, with their thresholds, before running the
simulations, so that a result could fail. Whatever we tested after
seeing the results is reported as post hoc and has no value as a
replication. The comparisons with Thompson et al. (2020) and
Hajian-Forooshani & Chase (2026) had no criteria of this kind; they were
compared instead with the implementation or the simulations archived by
the authors.

## Nesting map

The table below places seven published models relative to the package:
the level and time scale of each one, and its status. The figure shows
which mechanisms of each model the package has.

| Model | Level and time scale | Status in comdynamite |
|----|----|----|
| Thompson et al. (2020) | Populations, ecological time | Native: the engine implements its equations; validated against analytical results, mcomsimr, and the article ([appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#thompson2020)) |
| Hajian-Forooshani & Chase (2026) | Populations, ecological time | Native: a special case of the engine with a pulse in the environment; replicated, with mean changes indistinguishable from their archived simulations ([appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#hajian2026)) |
| Urban & De Meester (2009) | Individuals with loci, ecological time | Replicated in part; five of seven results reproduced by the individual-based engine ([appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#urban2009)) |
| Leibold et al. (2019) | Individuals with loci, ecological time | Replicated by the individual-based engine: local dominance, regional neutrality, and persistence of both species ([appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#leibold2019)) |
| Cabral & Kreft (2012) | Stage-structured populations, ecological time | Ecological analogue only; not run |
| Cabral, Wiegand & Kreft (2019), BioGEEM | Stage-structured populations, deep time on an island | Out of scope: weak analogue, not run |
| Hagen et al. (2021), gen3sis | Species as sets of populations, deep time | Out of scope: partial analogue, not run |

![Mechanisms of the seven models and their status in comdynamite. Blank
cells are mechanisms that the model does not have. Notice that the
options added for the two replications, including the individual-based
engine, fill all the gaps of the individual-based models, whereas the
stage structure, metabolic constraints, and changing landscapes of the
deep-time models remain missing.](nesting_map.png)

Mechanisms of the seven models and their status in comdynamite. Blank
cells are mechanisms that the model does not have. Notice that the
options added for the two replications, including the individual-based
engine, fill all the gaps of the individual-based models, whereas the
stage structure, metabolic constraints, and changing landscapes of the
deep-time models remain missing.

## Results of the replications

The package has two engines. The quantitative-genetic engine,
[`simulate_metacommunity()`](https://provetelab.org/comdynamite/reference/simulate_metacommunity.md),
follows populations and their mean traits, and the individual-based
engine,
[`simulate_individuals()`](https://provetelab.org/comdynamite/reference/simulate_individuals.md),
follows individuals with loci. The models of Thompson et al. (2020),
Hajian-Forooshani & Chase (2026), Livingston et al. (2017), McPeek et
al. (2024), and Wisnoski & Shoemaker (2022) were run with the first one
without trait evolution.

| Model | Level and time scale | Engine | Criteria fixed in advance | Outcome | Main departure | Details |
|----|----|----|----|----|----|----|
| Thompson et al. (2020) | Populations, ecological time | Quantitative-genetic | None registered; analytical results and 160 comparisons with mcomsimr in each of two designs | Reproduced: no comparison was significant, and hypotheses H1, H2, H3, H5, and H6 appear | The article and its archived code differ in several points that change the results; H4 holds for competition, but for niche breadth it depends on the scenario | [Appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#thompson2020) |
| Hajian-Forooshani & Chase (2026) | Populations, ecological time | Quantitative-genetic | None registered; 2268 settings compared with their archived simulations | Reproduced: three figures, correlations of 0.998 to 0.999 with their means | None in the results; a control without disturbance shows that part of the homogenisation is background | [Appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#hajian2026) |
| Urban & De Meester (2009) | Individuals with loci, ecological time | Both | Seven hypotheses with thresholds (individual-based engine) | 5 of 7 | The loss of the source at high dispersal was not reproduced; the priority effect with mutation fell short of its threshold (74.7% against 75%) | [Appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#urban2009) |
| Leibold et al. (2019) | Individuals with loci, ecological time | Both | Five criteria (individual-based engine); three criteria (quantitative-genetic engine at their realised dispersal) | 5 of 5 with the individual-based engine; 2 of 3 with the quantitative-genetic engine | The quantitative-genetic engine loses one species faster than their model | [Appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#leibold2019) |
| Livingston et al. (2017) | Populations of two prey and a predator, weeks of a microcosm experiment | Quantitative-genetic, with the trophic module | Three qualitative criteria (C1 to C3); later, the partition within two standard errors of the observed one | Empirical partition exact to the last digit; simulation partial | The simulated predator spread too easily, and no version reproduced the partition quantitatively | [Appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#livingston2017) |
| McPeek et al. (2024) | Populations split into clonal lineages, ecological time | Quantitative-genetic, with the trophic module | Equivalence with a transcription of their code (R0), and R1 to R3 on their Tables 1 and 2 | Exact to numerical precision; all criteria passed | Six cells of “no selection” under passive dispersal, one category of distortion, and one polymorphism | [Appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#mcpeek2024) |
| Durães et al. (2016) | Individuals with fixed traits, stream insects with two dispersal stages | Individual-based | Two mechanical checks (D1, D2), six qualitative criteria (D3) on their Figs. 5 and 6, and equivalence with their code (R0) | D1 and D2 passed; 3 of 6 in D3 on our network; equivalence with their published code (R0) after adding their draw with replacement; 4 or 5 of 6 in D3 on their network | Their draw with replacement was first missing; on their network, richness under strong dispersal was not higher in every niche scenario | [Appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#duraes2016) |
| Wisnoski & Shoemaker (2022) | Populations with a seed bank, ecological time | Quantitative-genetic, with [`dormancy_control()`](https://provetelab.org/comdynamite/reference/dormancy_control.md) | Five criteria (W1 to W5) on their Figure 2; after reading their code, two new criteria (W4′, W5′) on new landscapes | W1 to W3 passed; W4′ and W5′(b) passed; W5′(a), the minimum dispersal for persistence, failed with the survival of their equation and passed with that of their code | Their code and equation differ in the survival of the bank, and the dispersal threshold depends on it | [Appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#wisnoski2022) |

## Validated analysis methods

Three functions of the package implement the methods of Leibold et
al. (2010) and Peres-Neto et al. (2012), which have MATLAB code in their
supplements. Up to version 0.19.0 the functions were translations of
that code, and the present ones give the same results. They were checked
against the original code, against the simulations of the articles, and
against the data of the first one
([appendix](https://provetelab.org/comdynamite/articles/replication-appendix.html#clade-methods)).

| Method | Function | Check | Outcome |
|----|----|----|----|
| Phylogenetic eigenvector and its global test (Peres-Neto et al. 2012) | [`phylo_vector()`](https://provetelab.org/comdynamite/reference/phylo_vector.md) | Original MATLAB code run in Octave; type I error and power with 1000 data sets | Agreement to within 1e-13; with the larger p-value, type I error of 0.040 to 0.051 and power of 0.877 to 0.941, against 0.880 to 0.948 in the article |
| Partition of the trait gradient between environment and space (Peres-Neto et al. 2012) | [`trait_partition()`](https://provetelab.org/comdynamite/reference/trait_partition.md) | Their Table 5; type I error and power of the tests of the fractions | Same pattern among scenarios, with three parts that remain different; the tests of fractions `a` and `c` were replaced, because the original ones lose their power when the other set explains much |
| Test of predictors at the nodes of a phylogeny (Leibold et al. 2010) | [`node_test()`](https://provetelab.org/comdynamite/reference/node_test.md) | Rates of rejection per node; their daphniid data | The joint permutation of the article is valid only when neither environment nor phylogeny acts; the environmental results match their Figure 3a at several nodes and differ most at nodes with rare species |

## What the replications show

The models closest to comdynamite in level and time scale are the ones
that could be replicated. The two population models built on the
equations of Thompson et al. (2020) are special cases of the engine, and
their results were reproduced without new mechanisms. The model of
McPeek et al. (2024) was also reproduced, to numerical precision, with
the trophic module and habitat selection as a dispersal rule.
Conversely, the two individual-based models departed from the original
results in ways that the added mechanisms explained only in part, until
the individual-based engine ran them with their own demography and
reproduced most of their results. This seems to be the general lesson of
the replications: matching structure is necessary but not sufficient,
because the results of individual-based models depend on their
demography and on how genetic variance is generated and lost, which a
quantitative-genetic engine represents only through its assumptions
about the variance. For Leibold et al. (2019), part of the departure
came instead from our translation of their dispersal rate, which
overstated it about 20 times. The experiment of Livingston et al. (2017)
is the only case closed as a partial replication: its qualitative
criteria can be met, but no version of the model reproduced the
variation partitioning quantitatively together with the dynamics of the
microcosms.

## Models out of scope

Three models of the nesting map were not run. The model of Cabral &
Kreft (2012) shares the population level and the ecological time scale,
but its three life stages, its rates scaled by metabolic theory, and its
Allee effects have no counterpart in the package, so a comparison would
be an analogue rather than a replication. BioGEEM (Cabral, Wiegand &
Kreft 2019) extends that model to an island over 2.21 million yearly
steps and has no quantitative genetics, so the two models overlap
little; its code has no license, so it was consulted but not used.
gen3sis (Hagen et al. 2021) is an engine built for deep time, on
landscapes whose habitable sites and connection costs change over tens
of millions of years. Its geographic speciation has a direct counterpart
in `speciation_control(mode = "geographic", divergence = "gradual")`,
but cost-distance dispersal and changing landscapes are missing, so the
two engines are complementary rather than nested. The deep-time models
are out of scope by design, and the stage-structured models of Cabral
and colleagues would require a demographic module that the package does
not have.

## What could not be verified

The distribution of species optima and the kernel strength of Thompson
et al. (2020) are not in the main text. For Urban & De Meester (2009),
the supplementary figures were not accessible, and for Leibold et
al. (2019) only Table S2 of the supplement was consulted at first; its
full model description and their code were consulted later. Cabral &
Kreft (2012) was taken from the Early View version, where some exponents
and signs were lost in text extraction, and its Appendix S1 was not
consulted; nor were the appendices of Cabral et al. (2019) or the
supplementary notes of Hagen et al. (2021). The settings proposed for
the last three models were written from the function signatures and were
not run. For Hajian-Forooshani & Chase (2026), the comparison with their
archived simulations used the kernel \exp(-0.1\\d); their second kernel
was checked only by eye in one figure, and their dispersal rate of
10^{-2} and niche breadths of 0.1, 0.15, and 0.35 were not run.

The full record of the post hoc investigations, with the original
article of each replication, is kept in the repository under
[`dev/replications/`](https://github.com/diogoprov/comdynamite/tree/main/dev/replications),
and the scripts are in
[`data-raw/`](https://github.com/diogoprov/comdynamite/tree/main/data-raw).

## References

Cabral, J. S., & Kreft, H. (2012). Linking ecological niche, community
ecology and biogeography: insights from a mechanistic niche model.
*Journal of Biogeography*, 39, 2212–2224.
<https://doi.org/10.1111/jbi.12010>

Cabral, J. S., Valente, L., & Hartig, F. (2017). Mechanistic simulation
models in macroecology and biogeography: state-of-art and prospects.
*Ecography*, 40, 267–280. <https://doi.org/10.1111/ecog.02480>

Cabral, J. S., Wiegand, K., & Kreft, H. (2019). Interactions between
ecological, evolutionary and environmental processes unveil complex
dynamics of insular plant diversity. *Journal of Biogeography*, 46,
1582–1597. <https://doi.org/10.1111/jbi.13606>

Durães, L., Roque, F. O., Siqueira, T., Santos, A. M., Borges, M. A., &
Rezende, R. S. (2016). Simulating the role of connectivity in shaping
stream insect metacommunities under colonization cycle dynamics.
*Ecological Modelling*, 334, 19–26.
<https://doi.org/10.1016/j.ecolmodel.2016.04.020>

Hagen, O., Flück, B., Fopp, F., Cabral, J. S., Hartig, F., Pontarp, M.,
Rangel, T. F., & Pellissier, L. (2021). gen3sis: A general engine for
eco-evolutionary simulations of the processes that shape Earth’s
biodiversity. *PLOS Biology*, 19, e3001340.
<https://doi.org/10.1371/journal.pbio.3001340>

Hajian-Forooshani, Z., & Chase, J. M. (2026). Disturbance interacts with
dispersal and niche breadth to shape scale-dependent diversity change in
metacommunities. *The American Naturalist*, 207, 838–850.
<https://doi.org/10.1086/739955>

Leibold, M. A., Economo, E. P., & Peres-Neto, P. (2010). Metacommunity
phylogenetics: separating the roles of environmental filters and
historical biogeography. *Ecology Letters*, 13, 1290–1299.
<https://doi.org/10.1111/j.1461-0248.2010.01523.x>

Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., &
Vanoverbeke, J. (2019). Regional neutrality evolves through local
adaptive niche evolution. *Proceedings of the National Academy of
Sciences*, 116, 2612–2617. <https://doi.org/10.1073/pnas.1808615116>

Livingston, G., Fukumori, K., Provete, D. B., Kawachi, M., Takamura, N.,
& Leibold, M. A. (2017). Predators regulate prey species sorting and
spatial distribution in microbial landscapes. *Journal of Animal
Ecology*, 86, 501–510. <https://doi.org/10.1111/1365-2656.12639>

McPeek, M. A., Resetarits, W. J., & Holt, R. D. (2024). The evolution of
passive dispersal versus habitat selection have differing emergent
consequences in metacommunities. *Philosophical Transactions of the
Royal Society B*, 379, 20230126.
<https://doi.org/10.1098/rstb.2023.0126>

Peres-Neto, P. R., Leibold, M. A., & Dray, S. (2012). Assessing the
effects of spatial contingency and environmental filtering on
metacommunity phylogenetics. *Ecology*, 93, S14–S30.
<https://doi.org/10.1890/11-0494.1>

Thompson, P. L., Guzman, L. M., De Meester, L., Horváth, Z., Ptacnik,
R., Vanschoenwinkel, B., Viana, D. S., & Chase, J. M. (2020). A
process-based metacommunity framework linking local and regional scale
community ecology. *Ecology Letters*, 23, 1314–1329.
<https://doi.org/10.1111/ele.13568>

Urban, M. C., & De Meester, L. (2009). Community monopolization: local
adaptation enhances priority effects in an evolving metacommunity.
*Proceedings of the Royal Society B*, 276, 4129–4138.
<https://doi.org/10.1098/rspb.2009.1382>

Wisnoski, N. I., & Shoemaker, L. G. (2022). Seed banks alter
metacommunity diversity: the interactive effects of competition,
dispersal and dormancy. *Ecology Letters*, 25, 740–753.
<https://doi.org/10.1111/ele.13944>
