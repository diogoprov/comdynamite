# Consultas da revisão de `perguntas-em-aberto.md`

Anexo de métodos. Todas as consultas rodaram em 2026-12-24. Este arquivo guarda o texto
exato de cada consulta, para que a revisão possa ser refeita.

## Undermind (`launch_deep_search`)

Workspace "DAMOCLES paper (comdynamite)". O objetivo abaixo é o texto enviado, sem edição.
"Relevantes" é o número de artigos acima do limiar de relevância do próprio Undermind
(r ≥ 1) quando a busca terminou.

### T1 inferring metacommunity processes from patterns

Relevantes: 32.

```
I want to find studies that use simulation models of metacommunities (with known niche breadth, competition strength and dispersal rate) to test whether these processes can be inferred back from observed community patterns, for example with approximate Bayesian computation, machine learning or "virtual ecologist" approaches. I am especially interested in papers that state open problems: which summary statistics make the processes identifiable, whether short time series help, whether site- and species-level (internal structure) statistics improve inference over global averages, and what happens when the fitted model is misspecified. Papers that explicitly frame these as unresolved gaps are most central.
```

### T2 imperfect detection and community inference

Relevantes: 99.

```
I want to find studies on how imperfect detection of species biases inference about community assembly and community structure, including phylogenetic and functional diversity metrics (such as standardized effect sizes of MPD and MNTD), beta diversity, and model-based inference of assembly processes. Central papers either show by simulation that non-detection creates spurious patterns (for example apparent phylogenetic clustering, especially when detectability itself has phylogenetic signal), study how many repeat visits are needed, or distinguish temporary emigration or unavailability from other processes such as dormancy. Papers that explicitly state these as open problems are most relevant.
```

### T3 evolving metacommunities and monopolization

Relevantes: 148.

```
I want to find theoretical and simulation studies of evolving metacommunities: local adaptation interacting with dispersal and species sorting, monopolization effects (local adaptation reinforcing priority effects), community assembly as a race between immigration and adaptation, emergence of apparent regional neutrality through local niche evolution, eco-evolutionary responses of many co-evolving species to directional environmental change, and the effect of rapid evolution on species coexistence measured with modern coexistence theory. Most central are papers that state what remains unknown, for example whether monopolization leaves detectable signatures in community data (beta diversity, phylogenetic structure) or whether evolution stabilizes or destabilizes coexistence in multispecies spatial settings.
```

### T4 dormancy storage effect and metacommunities

Relevantes: 139.

```
I want to find theoretical and simulation studies on dormancy and seed or egg banks in community ecology: the temporal storage effect and its quantification, dormancy as dispersal through time within metacommunities, whether dispersal in space and dispersal in time are substitutes or complements for maintaining local and regional diversity (and how this depends on temporal autocorrelation of the environment), separating temporal from spatial storage effects in data, and how dormancy interacts with local adaptation or evolutionary dynamics (for example by buffering selection). Most central are papers that state what remains unknown about these questions.
```

### T5 dendritic river network metacommunities

Relevantes: 269.

```
I want to find theoretical, simulation and experimental studies on metacommunities and populations in dendritic river networks: how dispersal mode (downstream-only drift, bidirectional in-stream movement, overland dispersal) interacts with network position to produce diversity gradients from headwaters to mainstem, whether such processes can be inferred back from community data, how flood pulses or disturbance and temporary connectivity shape community and phylogenetic structure, and local adaptation or evolution along river networks (for example whether isolated headwaters favor local adaptation or monopolization). Most central are papers that state open questions about these topics.
```

### T6 phylogenetic and functional structure as evidence of assembly

Relevantes: 112.

```
I want to find simulation studies that evaluate the statistical performance (type I error and power) of methods used to infer community assembly from phylogenetic and functional structure: standardized effect sizes of MPD and MNTD (NRI/NTI), phylogenetic beta diversity, principal coordinates of phylogenetic structure (PCPS), node-based tests, trait–environment gradient tests, and comparisons between trait-based and phylogeny-based inferences. Central papers vary the mode of trait evolution (Brownian motion, Ornstein–Uhlenbeck, discrete) and assembly process (environmental filtering, competition, including competition with fitness hierarchies that produces clustering), or ask how much local phylogenetic structure is set by regional history (speciation, colonization) versus present-day assembly. Papers that explicitly state open methodological questions are most relevant.
```

### T7 speciation in spatial eco-evolutionary community models

Relevantes: 187.

```
I want to find mechanistic, spatially explicit eco-evolutionary simulation models that generate both species and phylogenies from population-level processes (speciation via divergence, protracted speciation, adaptive radiation on landscapes, models such as gen3sis or the general dynamic model of island biogeography), and studies that use such models to test whether diversification rates, phylogenetic tree shape, or community phylogenetic structure carry signatures of the underlying ecological processes (competition, environmental filtering, dispersal limitation). Most central are papers stating open questions, e.g. whether diversity-dependence detected by phylogenetic methods reflects ecological limits in the simulator, or how local community assembly and regional diversification feed back on each other.
```

### T8 multitrophic metacommunities and trophic dispersal scales

Relevantes: 185.

```
I want to find theoretical and simulation studies of multitrophic (food web) metacommunities: how differences in dispersal scale or rate among trophic levels (for example predators dispersing farther than prey) affect alpha and beta diversity of each trophic level and the spatial coupling between levels, how trophic position modulates species sorting versus mass effects, and how coevolution of prey and predator traits (attack or defense traits) reorganizes interaction networks across space or environmental gradients (spatial turnover of interactions). Most central are papers that state open questions about these topics or test them with spatially explicit models.
```

### T9 urban eco-evolution and community trait filtering

Relevantes: 175.

```
I want to find studies on urban eco-evolutionary dynamics at the community level: whether urbanization changes community trait distributions mainly by filtering species (interspecific turnover) or by selecting or plastically shifting traits within species (intraspecific variation), how to partition these two contributions along urbanization gradients, and whether local adaptation or evolutionary rescue can let species persist in fragmented, strongly selective urban landscapes where filtering would otherwise exclude them. Both empirical and theoretical or simulation work is relevant; most central are papers that state open questions, such as the lack of methods to separate interspecific filtering from intraspecific evolution in urban community data.
```

### T10 simulation-based inference for community and metacommunity models

Relevantes: 65.

```
I want to find studies applying or evaluating simulation-based (likelihood-free) inference for community ecology, metacommunity or biodiversity models: approximate Bayesian computation (rejection, regression, sequential Monte Carlo, ABC random forests for model choice and parameter estimation) and neural methods (neural posterior estimation, neural likelihood/ratio estimation), including comparisons of calibration and coverage of credible intervals, the number of simulations needed, choice of summary statistics, identifiability, and transferability of inferred parameters across regions or spatial cross-validation. Most central are papers comparing methods or stating open problems in applying them to community-assembly models; population-genetic ABC is relevant only for methodological comparisons.
```

### T11 evolutionary and community rescue in metacommunities

Rodada posterior, lançada no mesmo dia, depois do merge da primeira versão. Relevantes: 160.

```
I want to find theoretical, simulation and experimental studies of evolutionary rescue and community rescue in spatially structured, multispecies settings (metacommunities, fragmented landscapes, networks of patches). Central questions: how dispersal and connectivity, the number of competing species, and the rate and pattern of environmental change determine whether adaptation prevents extinctions; how to distinguish evolutionary rescue (adaptation prevents a loss that would otherwise happen) from community rescue (the community persists through species replacement) and from demographic rescue by immigration; whether rescue leaves a detectable signature in community survey data; and how counterfactual or controlled simulations (with versus without genetic variation) can attribute persistence to evolution. Papers that explicitly state open problems or untested predictions about rescue in multispecies metacommunities are most central; single-population rescue theory is relevant mainly when it states what is missing for communities.
```

## OpenAlex (`calculate_works`, `group_works`)

Um OQL por tema, restrito a artigos e revisões de 2015 a 2025. Os termos de cada tema saíram
do contexto da seção correspondente e foram testados com `keyword_search` e com
`search_works(preview = TRUE)` antes da contagem.

### T1

```
get works where title-abstract-keywords has (metacommunity or metacommunities or "community assembly") and title-abstract-keywords has (simulation or simulated or "approximate Bayesian computation" or "virtual ecologist" or "machine learning" or "random forest") and title-abstract-keywords has ("infer*" or identifiability or "disentangl*" or "recover*") and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 9, 9, 12, 10, 10, 3, 6, 9, 6, 10, 13 (total 97).

### T2

```
get works where title-abstract-keywords has ("imperfect detection" or "detection probability" or "imperfect detectability" or "false absence*" or "occupancy model*") and title-abstract-keywords has ("phylogenetic diversity" or "functional diversity" or "community assembly" or "beta diversity" or "phylogenetic structure" or metacommunity or "community composition") and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 9, 11, 12, 8, 11, 14, 17, 10, 19, 18, 13 (total 142).

### T3

```
get works where title-abstract-keywords has ("local adaptation" or "eco-evolutionary" or "rapid evolution" or "evolving metacommunit*" or monopolization) and title-abstract-keywords has (metacommunity or metacommunities or coexistence or "community assembly" or "species sorting") and title-abstract-keywords has (model or simulation or theory or theoretical) and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 20, 11, 19, 15, 19, 17, 27, 28, 30, 32, 30 (total 248).

### T4

```
get works where title-abstract-keywords has (dormancy or "seed bank" or "egg bank" or "storage effect" or "temporal dispersal" or "dispersal in time") and title-abstract-keywords has (coexistence or metacommunity or metacommunities or "species diversity" or "community assembly") and title-abstract-keywords has (model or simulation or theory or theoretical) and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 10, 14, 14, 12, 15, 8, 16, 16, 19, 18, 11 (total 153).

### T5

```
get works where title-abstract-keywords has ("dendritic network*" or "river network*" or "stream network*" or "dendritic ecological network*") and title-abstract-keywords has (metacommunity or metacommunities or biodiversity or "community assembly" or "beta diversity" or "local adaptation") and title-abstract-keywords has (model or simulation or theory or theoretical) and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 14, 15, 26, 14, 12, 20, 17, 18, 21, 16, 32 (total 205).

### T6

```
get works where title-abstract-keywords has ("phylogenetic structure" or "phylogenetic community structure" or "phylogenetic clustering" or "phylogenetic overdispersion" or "net relatedness index" or "nearest taxon index" or "functional structure") and title-abstract-keywords has ("community assembly" or "environmental filtering" or "habitat filtering" or "competitive exclusion" or "limiting similarity") and title-abstract-keywords has (simulation or simulated or "type I error" or "statistical power" or "null model*") and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 11, 11, 12, 4, 4, 5, 12, 11, 10, 11, 14 (total 105).

### T7

```
get works where title-abstract-keywords has (speciation or diversification or "lineage diversification") and title-abstract-keywords has (metacommunity or metacommunities or metapopulation or "spatially explicit" or "community assembly") and title-abstract-keywords has ("eco-evolutionary" or mechanistic or "individual-based" or simulation or "process-based") and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 6, 13, 10, 16, 10, 9, 15, 18, 9, 8, 13 (total 127).

### T8

```
get works where title-abstract-keywords has (multitrophic or "multi-trophic" or "food web*" or "trophic level*" or "predator-prey" or "trophic metacommunit*") and title-abstract-keywords has (metacommunity or metacommunities or "spatial food web*" or "meta-food web*" or "metaecosystem*") and title-abstract-keywords has (model or simulation or theory or theoretical) and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 5, 9, 16, 14, 12, 14, 12, 9, 16, 11, 8 (total 126).

### T9

```
get works where title-abstract-keywords has (urban or urbanization or urbanisation or city or cities) and title-abstract-keywords has ("eco-evolutionary" or "rapid evolution" or "phenotypic change" or "local adaptation" or "evolutionary rescue" or "intraspecific trait variation") and title-abstract-keywords has (community or communities or "community assembly" or "trait filtering" or "environmental filtering" or metacommunity) and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 6, 4, 9, 11, 15, 23, 19, 14, 18, 19, 34 (total 172).

### T10

```
get works where title-abstract-keywords has ("approximate Bayesian computation" or "simulation-based inference" or "neural posterior estimation" or "likelihood-free" or "ABC random forest*") and title-abstract-keywords has (ecology or ecological or community or communities or biodiversity or metacommunity or "population dynamics") and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 34, 25, 34, 34, 35, 34, 31, 31, 25, 19, 28 (total 330).

### T11

```
get works where title-abstract-keywords has ("evolutionary rescue" or "community rescue" or "adaptive rescue") and title-abstract-keywords has (metacommunity or metacommunities or community or communities or "multispecies" or "multi-species" or competition or competitor*) and year >= (2015) and year <= (2025) and type is (article or review)
```

Trabalhos por ano, 2015 a 2025: 6, 4, 6, 3, 9, 11, 8, 4, 13, 6, 13 (total 83). De 2020 a 2024:
42 trabalhos, mediana de 13 citações, FWCI mediano 0,96, 19,0 % no décimo mais citado.
Revistas com mais trabalhos: Proc. R. Soc. B (7), PNAS (4), Oikos (4), Am. Nat. (3), Evol.
Appl. (3), Glob. Change Biol. (3). Uma primeira versão com "genetic rescue" achou 114
trabalhos e foi descartada, porque o termo nomeia outro conceito, da genética da conservação
(fluxo gênico em populações endogâmicas).

## Risco de ser furado (`search_works`, `preview = TRUE`)

Uma consulta por pergunta, sem filtro de ano nem de tipo. "Diretos" são os trabalhos que
testam a mesma pergunta por simulação, segundo a minha leitura dos títulos e resumos da
amostra (até 25 por consulta), conferida com os relatórios do Undermind. É uma contagem por
julgamento, não automática. As linhas abaixo são o registro bruto da revisão, em inglês. Só os
DOIs escritos aqui foram conferidos com `resolve_references`; nomes sem DOI não foram
conferidos e não são citados no arquivo principal.

- Q1 summary statistic* AND metacommunity|community assembly AND identifiab*|ABC|random forest: n=6; direct: Guzman et al. 2022 Ecology (10.1002/ecy.3683), Huang et al. 2023 Oikos (10.1111/oik.10166), Overcast 2019 (MESS). -> 2-3 direct
- Q2 internal structure|site-level|species-level AND metacommunity AND infer*|ABC AND simulat*: n=1 (irrelevant) -> 0 direct (Undermind T1 to inform)
- Q3 model misspecification AND metacommunity|community assembly|community ecology: n=1 (review) -> 0 direct
- Q4 imperfect detection|detectability AND phylogenetic structure/diversity AND simulat*: n=77; direct: Frishkoff 2017 (phylogenetic occupancy, but corrects rather than tests SES bias); none with phylogenetically structured detectability on SES -> 1 partial
- Q5 number of visits... AND metacommunity|ABC|community composition AND simulat*: n=0; Wan25 & Hog21 (Undermind) do visits for beta/JSDM not ABC -> 0 direct, 2 adjacent
- Q6 temporary emigration|availability AND dormancy|dormant AND occupancy|detection: n=386 (noisy); direct at population level: Kéry & Gregg 2004 (plants with dormancy, 10.32800/abc.2004.27.0129), DePrenger-Levin 2025; none at community level -> 0 community-level
- Q7 monopolization|evolution-mediated priority AND simulat*|model: noisy n (economics); direct ecological: Urban & De Meester 2009; signatures not tested (Undermind T3) -> 0 direct on signatures
- Q8 "regional neutrality": n=7, only Leibold et al. 2019 PNAS -> 0 direct on distinguishing
- Q10 rapid evolution|eco-evolutionary AND modern coexistence theory|coexistence mechanism*|niche difference*|storage effect: n=55; direct (2-sp, nonspatial): Yamamichi et al. 2022, 2023 Ecol Lett; Kremer & Klausmeier 2017 -> several 2-sp; none multispecies spatial
- Q11 dormancy|seed bank AND dispersal AND metacommunity AND model: n=19; direct: Wisnoski & Shoemaker 2021 Ecol Lett (10.1111/ele.13944), Wisnoski 2026 preprint, Wisnoski et al. 2019 Am Nat -> 3 direct (high scoop)
- Q12 spatial storage effect / storage partition spatial temporal: n=52; direct methods: Sears & Chesson 2007; Johnson & Hastings 2022 (Undermind); Towers 2020 -> 2-3 (method exists; validation on sampled data absent)
- Q13 dormancy|bank AND monopolization|priority effect AND adaptation|evolution: n=20; direct: Lin et al. 2024 bioRxiv (10.1101/2024.11.03.621703) -> 1 direct (preprint; opposite of hypothesis)
- Q9 evolution AND dispersal AND climate change AND metacommunity|multispecies AND IBM|simulat*: n=58; direct: Thompson & Fronhofer (Undermind Tho18), Fielding & Pantel 2020 Genes (10.3390/genes11121433), Akesson 2021 (Undermind), Cortier 2021 -> >=4 direct (high scoop)
- Q14 dendritic|river network AND dispersal mode/overland/downstream AND metacommunity AND model: n=33; reviews/empirical many: Tonkin et al. 2017 FWB (10.1111/fwb.13037), Brown & Swan 2010, Liu 2013, Anderson & Hayes 2018 -> simulation of dispersal mode exists; ABC recovery of mode: 0 found (T5 Undermind to confirm)
- Q15 flood* AND phylogenetic structure/diversity AND river|floodplain|wetland: n=86, all empirical (e.g. Souza 2024 Ecol Evol, Gianasi 2024 STOTEN); simulation 0
- Q16 dendritic|river|headwater AND local adaptation|monopolization|priority AND model: n=20; direct: Fronhofer & Altermatt 2017 Ecography (10.1111/ecog.02761; metapopulation eco-evo in dendritic networks, single species); Blanchet 2020 review; multispecies monopolization 0
- Q17 type I error|power AND phylogenetic structure/NRI/NTI AND simulat*: n=21; direct: Hardy 2008 J Ecol, Miller 2017 Ecography, Kembel 2009 etc.; NOTE user's own preprint Provete 2026 EcoEvoRxiv 10.32942/x2xd6d "Branching times and dispersal, not tree imbalance, govern the performance of phylogenetic community–environment methods" covers part -> many (high scoop, partly self)
- Q18 competitive hierarchy|fitness difference AND phylogenetic/functional clustering: n=6; direct: Godoy et al. 2014 (empirical), Kasprzyk 2026 thesis; simulation test of distinguishing: 0-1
- Q19 phylo AND functional structure AND congruence AND community assembly AND simulat*: n=1 (Münkemüller et al. 2012 Ecography; OpenAlex: 2011, 10.1111/j.1600-0587.2011.07259.x) -> 1 direct (old)
- Q20 regional history|in situ speciation AND phylogenetic structure AND community assembly: n=11; empirical + Leibold et al. 2010 Ecol Lett (metacommunity phylogenetics); simulation partitioning: 0 found (T7 pending; Kallimanis 2021 Front Ecol Evol "Ability of Current Phylogenetic Clustering to Detect Speciation History" 10.3389/fevo.2021.617356 -> 1 direct)
- Q21 persistence|range size AND speciation/diversification rate AND simulat*/process-based: n=29; direct: few (Culshaw 2024 preprint review) -> T7 pending
- Q22 trait evolution rates AND community assembly/competition AND phylogen* AND simulat*: n=8; direct: Drury et al. 2016 Syst Biol (10.1093/sysbio/syw020) -> 1
- Q23 DAMOCLES ...: noisy; Pigot & Etienne 2015 Ecol Lett (method); validation with endogenous speciation: 0 found
- Q24 dispersal AND trophic level AND beta diversity AND metacommunity AND model: n=16; direct: Ye & Wang 2023 J Anim Ecol "Maintenance of biodiversity in multitrophic metacommunities: Dispersal mode matters" (10.1111/1365-2656.13933); Jabot & Bascompte 2012 PNAS; Elsässer 2026 preprint -> 2-3 direct (medium-high scoop)
- Q25 coevolution AND food web AND spatial AND model AND network structure: n=13; direct: Bolchoun et al. 2017 Sci Rep (10.1038/s41598-017-01921-y) -> 1
- Q26 urban AND intraspecific variation AND interspecific/community-weighted: n=43; empirical decompositions exist: Dahirel 2017 Ecology, Brans 2017 Phil Trans B, Cochard 2019; NOTE user's group: "Global South cities filter frog species but only weakly shift their populations" (Zenodo data 2026) -> empirical many, simulation 0
- Q27 urban AND evolutionary rescue|local adaptation AND fragmentation|gene flow AND model: n=18; simulation direct: 0 urban-specific
- Q27 (reformulated, theme 11) OQL: ("evolutionary rescue" | "community rescue") AND (metacommunity | metacommunities | multispecies | "multi-species" | competitor* | "species interactions" | community) AND (simulation | simulated | model | theory | "individual-based") AND (dispersal | connectivity | fragment* | spatial | patch*): n=25 (reranked sample); direct and partial: Thompson & Fronhofer 2019 (10.1073/pnas.1911796116; with vs without adaptive potential, no demographic-rescue partition), O'Connor, Fugère & Gonzalez 2020 (10.3389/fevo.2020.517434; dispersal and selection history) -> 2 partial on the three-way partition; general question (adaptation x dispersal under change) >=4, see Q9
- Q28 ABC AND neural/SBI AND ecology: n=46; mostly pop-genomics; community-model comparisons: 0 found in sample (T10 pending)
- Q29 spatial CV|transferab* AND ABC|process-based AND community/SDM: n=47; transferability of mechanistic models discussed (Radchuk 2019 TREE letter); ABC transfer between regions: 0
- Q30 (nova) OQL: ("patch extinction" | disturbance | "local extinction" | "extinction-recolonization") AND ("evolving metacommunit*" | monopolization | "eco-evolutionary" | "local adaptation") AND (metacommunity | metacommunities | "community assembly"): n=28; direct: Abernethy 2021 (10.1016/j.cnsns.2021.105746) -> 1
- Q31 (nova) OQL: ("intraspecific trait variation" | "intraspecific variability" | "individual-based") AND ("environmental filtering" | "habitat filtering") AND (competition | "limiting similarity") AND (simulation | simulated | "approximate Bayesian computation" | virtual): n=6; direct: Botta-Dukát & Czúcz 2015 (10.1111/2041-210x.12450), Overcast et al. 2021 (10.1111/1755-0998.13514) -> 2
