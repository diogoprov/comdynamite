# Esqueleto da versão 2 do manuscrito: artigo vitrine (JBI, Methods)

Preparado em 2026-12-07, sobre o pacote na 0.16.0 (DOI 10.5281/zenodo.24947836). Segue três
orientações suas:

- **Introdução:** o esquema atual, com os gaps e o pacote entre o gen3sis e os IBMs.
- **Exemplos:** um ou dois, com simulações, e foco na integração dos modelos com ABC.
- **Validações e replicações:** fora do texto principal.

O exemplo 2 usava o `anurans`; desde 2026-12-08 (D9) é o caso Benício et al. (2021).

A estrutura segue a do artigo do herodotools na própria JBI (@Nakamura_2023), que li no PDF:

- abstract estruturado;
- introdução de cerca de 1200 palavras, com uma Fig. 1 conceitual que mostra as abordagens
  separadas e a integração que o pacote oferece;
- Materials and Methods aberto por uma descrição geral do pacote (cerca de 1650 palavras, com
  a Table 1 das funções e uma figura esquemática), seguida de subseções curtas por
  funcionalidade (130 a 390 palavras cada) e dos métodos de um estudo de caso;
- Results só do estudo de caso (cerca de 300 palavras, uma figura de mapas);
- Discussion de cerca de 1650 palavras;
- 3 figuras e 1 tabela, sem seção de validação.

**Como usar.**
- Cada bloco `[P#]` é um parágrafo a escrever. Os tópicos dizem o que o parágrafo precisa
  conter (afirmação, números, fonte), não como dizer. Não há prosa pronta.
- As chaves `@Key` existem em `paper/references.bib`. `[CITAR: ...]` marca referências que
  ainda não estão no `.bib` e precisam ser conferidas antes de entrar.
- `(texto atual: P#)` aponta o parágrafo de `paper/_body.qmd` que pode ser reaproveitado.

**Orçamento** (limite de 6000): introdução ≈ 900; métodos ≈ 2500; resultados ≈ 900;
discussão ≈ 1200; total ≈ 5500, com folga para as legendas.

---

## Abstract (estruturado, como o do herodotools)

- **Aim:** simular metacomunidades eco-evolutivas em tempo ecológico e inferir os processos
  a partir dos padrões.
- **Location:** aplicação geral; exemplo na Mata Atlântica de São Paulo, Brasil.
- **Taxon:** qualquer; exemplo com anuros.
- **Methods:** o fluxo simular → observar → resumir → inferir; um caso com verdade conhecida e
  um caso empírico.
- **Results:** o que dados de comunidade recuperam (G, intensidade da deriva, dispersão e
  competição, mas não Ne); no caso Benício, o que o desenho separa (só a taxa por região), a
  inferência restrita e o desajuste no PPC.
- **Main conclusions:** desenho do estudo antes da coleta; o pacote como plataforma.

---

## 1 Introduction (≈ 900)

**[P1] Processos de montagem.** (texto atual: P1) @leibold2004metacommunity;
@leibold2018metacommunity; @Thompson_2020.

**[P2] Duas tradições.** (texto atual: P2)
- IBMs com loci, uma pergunta por vez (@Urban_2009; @Leibold_2019).
- Modelos de tempo profundo, em paisagens que mudam (@Hagen_2021; @Cabral_2019).

**[P3] A terceira peça que falta: a inferência.**
- Modelos estatísticos de comunidade (@ovaskainen2017community) e ABC com modelos neutros ou
  de nicho (ecolottery, @munoz2018ecolottery; MESS, @overcast2021unified) ligam modelo e
  dados.
- Esses modelos não deixam os nichos evoluírem dentro da metacomunidade.
- ⚖ D1: afirmar isso só depois de uma busca; até lá, com escopo restrito.

**[P4] A lacuna.** (texto atual: P3) Falta um modelo:
- entre os dois, em tempo ecológico, com muitas espécies que se adaptam, derivam, trocam genes
  e especiam;
- rápido o bastante para milhares de repetições;
- acoplado à inferência.

Enquadramento: framework modular, no sentido de @cabral2017mechanistic.

**Fig. 1 (nova, conceitual, como a Fig. 1 do herodotools).** Quatro painéis:
- (a) IBMs: poucas espécies, genética detalhada, sem inferência;
- (b) tempo profundo: paisagens que mudam, especiação, escala de milhões de anos;
- (c) inferência em comunidades: dados e modelo ligados, mas nichos fixos;
- (d) comdynamite: populações com genética quantitativa em tempo ecológico, com a ponte para o
  ABC.

**[P5] Objetivo.** (texto atual: P4, refeito)
- Apresentar o pacote e o fluxo da simulação à inferência.
- Mostrar dois casos:
  - um com verdade conhecida, para perguntar o que dados de comunidade dizem sobre a evolução;
  - um empírico e biogeográfico: as conclusões de Benício et al. (2021) refeitas como um único
    modelo gerador.

---

## 2 Materials and Methods

### 2.1 General description of comdynamite (≈ 800)

**[P6] O que é o pacote.** R, licença MIT, CRAN ou GitHub, versão citada; padrões rOpenSci
(srr, pkgcheck), em uma frase.

**[P7] O fluxo.** Quatro etapas, todas trocando o objeto `mc_sim`:

| Etapa | Funções |
|:--|:--|
| simular | `simulate_metacommunity()`, `simulate_evolving_metacommunity()`, `simulate_individuals()` |
| observar | `observe_detection()`, `sample_individuals()` |
| resumir | `summary_stats()`, `population_stats()` |
| inferir | `abc_table()`, `abc_recovery()`, `abc_choose()`, `abc_fit()`, `abc_calibrate()`, `abc_sequential()`, `abc_ppc()`, `abc_cv()` |

A saída é lida também pelas funções de análise do pacote: comunidade, filogenia e
`as_herodotools()`.

**Fig. 2 (nova, esquemática, como a Fig. 2 do herodotools).** O fluxo, com as funções em cada
etapa.

**Table 1.** Funções principais, agrupadas pelas quatro etapas. Usar o conteúdo da tabela
atualizada que está no histórico deste arquivo (commit 5499343c), reorganizado.

**[P8] Validação.** Uma ou duas frases:
- o motor foi checado contra expectativas analíticas e pela replicação de modelos publicados
  (@Thompson_2020; @Hajian_2026; @Urban_2009; @Leibold_2019; McPeek et al. 2024
  [CITAR: doi 10.1098/rstb.2023.0126]), com critérios fixados antes de rodar;
- os resultados ficam na Tabela S1 e nos artigos do site.
- ⚖ D2: Tabela S1 no SI, ou só links. O herodotools não tem validação no texto; recomendo a
  Tabela S1, porque um simulador recebe essa pergunta do revisor.

### 2.2 Simulating eco-evolutionary metacommunities (≈ 450)

**[P9] Dinâmica.** (texto atual: P5) @Thompson_2020 e mcomsimr (@Thompson_mcomsimr):
crescimento pelo ajuste ao nicho, competição, dispersão, deriva.

**[P10] Genética quantitativa.** (texto atual: P16, equação, P20–P22, condensados)
- Seleção G(Ω + P)⁻¹d e deriva G/Ne (@Lande_1976; @Lande_1979); uma ou várias
  características.
- Variância constante, construída por mutação e erodida por deriva e seleção, ou loci.

**[P11] Especiação, tempo e indivíduos.**
- Especiação em quatro modos, com especiação prolongada (texto atual: P26–P27, em uma frase).
- Ambiente e dispersão que mudam no tempo (texto atual: P28, sem a restrição sobre
  especiação).
- `simulate_individuals()` roda o mesmo cenário com indivíduos, loci e reprodução sexuada,
  para checar a aproximação por populações; não especia.

⚖ D3: incluir a ilustração atual de amplitude e resgate (texto atual: P62–P63, Fig. 4) como
exemplo curto desta subseção? O herodotools mostra exemplos de brinquedo nas subseções.
Custa cerca de 300 palavras e uma figura (seria a quinta). Recomendação: uma frase com
remissão ao artigo do site, sem a figura.

### 2.3 Observing and summarising (≈ 250)

**[P12] Observar como no campo.**
- Detecção imperfeita (`observe_detection()`).
- Indivíduos medidos por população, com visitas, sessões e erro de medida
  (`sample_individuals()`).

**[P13] As mesmas estatísticas para simulações e dados.**
- `summary_stats()`: diversidade em várias escalas, decaimento com a distância, traço e
  ambiente, estrutura filogenética.
- `population_stats()`: variação entre e dentro de populações e mudança entre censos.

### 2.4 Inference by ABC (≈ 450)

**[P14] ABC com random forests.** (texto atual: P29)
- Escolha de modelo (@Pudlo_2016) e estimação (@Raynal_2019).
- Sem tolerância nem distância a escolher.

**[P15] Recuperar antes de inferir.**
- `abc_recovery()` e `abc_cv()`: o que o desenho permite estimar antes de olhar os dados.
- O argumento do artigo (texto atual: P72, que vira recomendação de uso).

**[P16] Calibrar, refinar, checar.**
- `abc_calibrate()` [CITAR: Rodrigues et al. 2018; conferir no help].
- `abc_sequential()` [CITAR: Dinh et al. 2025; conferir no help].
- `abc_ppc()` em estatísticas deixadas de fora; `abc_diagnose()`.

### 2.5 Case study 1: what can community data tell about evolution? (≈ 350)

**[P17] Desenho.** (texto atual: P32)
- Oito espécies, grade 10 × 10, ambiente estático ou com aquecimento.
- Seis parâmetros com prior uniforme: log G, emigração, σ, Ne/N, competição, V_E.
- Três visões dos dados: só abundâncias; mais o traço médio por espécie; mais as médias por
  população.
- 10.200 corridas por ambiente; 200 pseudo-observações.
- Critério fixado antes: R² ≥ 0,5 e cobertura de 90% entre 85 e 95%.

**[P18] Variações.**
- Reparametrização G/(Ne/N) (`data-raw/abc_g_ne.R`).
- Estatísticas de indivíduos (`population_stats()`; `data-raw/abc_identifiability.R`).
- Calibração e rodadas sequenciais (`data-raw/abc_recalibration.R`, `abc_sequential.R`).
- **Conferir se usam o mesmo cenário do P17.** Se não usam, descrever cada uma em uma frase
  como desenho próprio.

### 2.6 Case study 2: anurans of the Atlantic Forest of São Paulo (≈ 350)

Decidido em 2026-12-08 (D9): o caso Benício substitui o caso dos anuros urbanos, que vai para o
SI ou fica só na vignette (conteúdo antigo preservado no fim deste arquivo). Esqueleto em D8.
Rascunho abaixo escrito pela IA com o skill voz-provete, a seu pedido, em 2026-12-08: revisar
antes de usar; o AIdIT precisa registrar isso (ver Statements). Números conferidos nos `.rds`
das etapas 0a, 0b e 1 (`data-raw/benicio_unified*.rds`; roadmap 2zzc a 2zze).
Tamanho: cerca de 600 palavras, contra ≈ 350 do orçamento; candidatos a ir para o SI são a lista
das estatísticas e os tamanhos das tabelas de referência.

> Biogeographic studies often explain why regional assemblages differ by combining separate
> analyses of diversification, colonisation, trait evolution, and community structure, each fitted
> to the data on its own. I asked whether a single generative model can produce the patterns of
> such a study, and which of its conclusions the design can support, using the anurans of 14
> protected areas of the Atlantic Forest of São Paulo, Brazil, seven on the coast and in the
> Serra do Mar and seven inland [CITAR: Benício et al. 2021, J Biogeogr 48:2211–2225]. Benício et
> al. found higher speciation and earlier colonisation on the coast and niche conservatism in
> reproductive modes, using GeoSSE, lineage-through-time plots, ancestral range estimation, and
> phylogenetic and functional structure at three extents. I used their incidence of 112 species
> and their two dated trees, based on the phylogenies of Pyron and of Feng, from the CC0 data of
> the original study [CITAR: Dryad doi:10.5061/dryad.sf7m0cg65], grouped reproductive modes into
> pond, stream or phytotelma, and terrestrial or endotrophic, and assigned areas south of 23° S
> to the coast. The generator had four layers: (i) a regional pool simulated under GeoHiSSE with
> two hidden rate classes [CITAR: GeoSSE, Goldberg et al. 2011; GeoHiSSE, Caetano et al. 2018],
> of which 248 tips were kept, the size of the sequenced pool of the original study; (ii)
> reproductive mode evolving along this tree under an Mk model (`trait_mk()`); (iii) assembly in
> the 14 real areas, in which the incidence of non-pond modes inland was reduced by a filter $f$;
> and (iv) imperfect detection over three visits (`observe_detection()`). Each run was summarised
> by 37 statistics taken from the analyses of the original study, including tip diversification
> rates (`dr_rates()`; @Jetz_2012), the $\gamma$ statistic, the phylogenetic distance of each
> species to its nearest relative in the other region, node-based tests along latitude
> (`node_test()`; @Leibold_2010), and MPD and MNTD at three extents.
>
> I inferred the model in three steps and fixed the criteria of each step before running it.
> First, I asked whether eight models, crossing equal or faster speciation on the coast, a random
> or coastal origin with symmetric or asymmetric dispersal, and the presence or absence of the
> inland filter, could be told apart in simulated data, with 1,000 reference and 250 held-out runs
> per model. The eight models had to be classified with an error below 0.30, each factor with a
> marginal error below 0.20, and the ratio of speciation rates, dispersal asymmetry, and $f$ had to
> reach $R^2 \geq 0.5$ in `abc_recovery()`. Since a first version of the generator with constant
> rates (GeoSSE) failed this step and reproduced the shape of the real tree poorly, I revised it
> once, adding the hidden rate classes and statistics aimed at history and filtering, but kept the
> criteria. Second, I compared only the factor that could be separated, equal versus faster
> speciation on the coast, with dispersal asymmetry, root region, and $f$ as nuisance parameters of
> both models (3,000 reference and 500 held-out runs per model), and required a held-out error
> below 0.20 and the same choice with both trees. Finally, I simulated again the 200 reference runs
> closest to the data and recorded which observed statistics fell outside the 5–95% range of these
> runs. Since the eight-model forest had already been applied to the real data in the first step,
> the direction of the rate effect was known before the second step. Model choice and parameter
> estimation used random forests [@Pudlo_2016; @Raynal_2019] in abcrf v. 2.0 [CITAR: abcrf],
> with hisse v. 2.1.11 [CITAR: hisse] and ape v. 5.8.1 [@paradis2019ape] in R v. 4.6.2
> [@rcoreteam2026r].

---

## 3 Results (≈ 900)

### 3.1 Case study 1 (≈ 500)

**[P21] O que se recupera.** (texto atual: P60)
- Só com abundâncias: log G com R² 0,71 (estático) e 0,63 (aquecimento).
- Com o traço médio: 0,95 e 0,93.
- Dispersão e competição: R² ≥ 0,91. Largura de nicho: 0,54–0,69.
- Ne e V_E não se recuperam (R² ≤ 0,45).
- Ressalvas: ótimos ancestrais conhecidos (limite superior); só o modelo verdadeiro foi
  testado.

**[P22] Perguntar pela intensidade da deriva.** (`abc_g_ne.rds`, conferido)
- G/(Ne/N): R² 0,92–0,96.
- Resposta à seleção: 0,89–0,94.
- Ne/N: 0,29–0,61.
- Com mutação, V_m/Ne: 0,76–0,88.

**[P23] O que medir no campo.**
- V_E passa a ser recuperável com indivíduos medidos: R² 0,72–0,96, contra 0,15–0,45.
- Ne/N passa de 0,08–0,33 para 0,34–0,61.
- Mais populações amostradas vale mais que mais indivíduos por população.
- Dez censos sobem o R² de Ne/N em no máximo 0,07.

**[P24] Calibração e rodadas sequenciais.**
- Cobertura dentro de 2 EP em 15 de 20 casos (contra 2 de 20); intervalos até 30% mais
  estreitos.
- Rodadas sequenciais: intervalos 27% mais estreitos para dispersão e 19% para largura de
  nicho; cobertura 0,85 com poucas simulações efetivas.

**Fig. 3 (nova).** R² e cobertura por parâmetro e por visão dos dados. Precisa ser feita a
partir dos `.rds`.

### 3.2 Case study 2 (≈ 350)

Rascunho da IA com o skill voz-provete (2026-12-08), a revisar. Fig. 4 passa a ser a figura de
três painéis descrita em D8.

> The eight models could not be told apart in the design of Benício et al. [CITAR: Benício et al.
> 2021]. The out-of-sample error was 0.59 with constant rates and 0.62 with hidden rate classes,
> against 0.875 expected by chance, well above the threshold of 0.30. Only the rate factor was
> separated (marginal errors of 0.12 and 0.13), whereas the coastal origin with asymmetric
> dispersal was close to chance (0.38 and 0.42, against 0.50) and the inland filter fell just
> above the threshold (0.25 and 0.26). Among parameters, only the rate of change of reproductive
> mode was recovered ($R^2$ of 0.66 and 0.64), whereas the ratio of speciation rates (0.23 in both
> versions), dispersal asymmetry (−0.03 and −0.08), and the strength of the filter (0.45 and 0.28)
> were not. Interestingly, the hidden rate classes brought the observed MPD of all species from the
> edge into the range of the simulations, but the pattern of identifiability did not change. This
> means that the limit seems to lie in the design, an incidence matrix of 14 areas on a tree,
> rather than in the generator.
>
> When only the rate factor was compared, the two models were separated with a held-out error of
> 0.11, and both trees favoured faster speciation on the coast (posterior probability of 0.72 with
> the tree based on Pyron and 0.67 with that based on Feng), as concluded in the original study.
> The rate of change of reproductive mode was $10^{-1.70}$ per Myr (90% interval $10^{-2.67}$ to
> $10^{-1.04}$), in the upper half of its prior, which does not support strong conservatism of
> reproductive modes. However, 11 of the 37 observed statistics fell outside the 5–95% range of the
> posterior predictive runs, against about four expected by chance, among them the tip
> diversification rate of inland species, the MPD and MNTD of the coastal areas, and the similarity
> within the interior and between regions. Thus, the direction of the rate effect agrees with the
> original study, but the model reproduced the data poorly, and both inferences should be
> interpreted as conditional on this misfit. Unfortunately, the design cannot tell whether the
> interior was colonised from the coast, which would require a generator in which rates and
> dispersal change through time, or data that carry the timing of colonisation, such as dated
> phylogeographic samples.

---

## 4 Discussion (≈ 1200)

**[P28] O que o pacote acrescenta.** Do cenário à inferência no mesmo objeto. Comparar com:
- ecolottery (@munoz2018ecolottery) e MESS (@overcast2021unified): ABC sem evolução de traços;
- gen3sis (@Hagen_2021): tempo profundo;
- HMSC (@ovaskainen2017community): modelo estatístico;
- herodotools (@Nakamura_2023): complementar, porque o comdynamite gera os dados que ele lê.

Escopo restrito.

**[P29] Desenho antes da coleta.** Os dois casos mostram a mesma coisa:
- recuperar antes de interpretar;
- G/Ne em vez de Ne;
- muitas populações com poucos indivíduos;
- no caso Benício, a história de colonização não se separa com incidência em 14 áreas.

**[P30] Consequência para biogeografia.** (texto atual: P70) Nicho observado ≠ nicho da
espécie; verdade conhecida para testar métodos de distribuição.

**[P31] O desajuste como informação.** No caso Benício, o PPC aponta DR e estrutura regional
(11 de 37 estatísticas) como o que o gerador não captura; a revisão 0b corrigiu a forma da árvore
e mostrou que o limite de identificabilidade não vinha do gerador; o uso iterativo do fluxo.

**[P32] Limitações.**
- Tempo ecológico em paisagens estáticas (gen3sis; BioGEEM, @Cabral_2019).
- O motor de populações aproxima a genética: uma frase sobre as replicações, com remissão à
  Tabela S1.
- A identificabilidade depende do desenho.
- Os casos testam só o modelo verdadeiro (especificação errada em aberto).

**[P33] Síntese.**

---

## Supporting Information

- **Tabela S1:** validações e replicações, com os dois motores (conteúdo no commit 5499343c).
- **Fig. S1:** nesting map.
- Links para os artigos do site.

## Statements e metadados

- `_data.qmd`: 0.16.0 (DOI 10.5281/zenodo.24947836), ou a versão seguinte se a D4 (b) mudar
  `data-raw/abc_anurans.R`.
- AIdIT: refletir o uso real (a IA fez o mapa, o esqueleto, a conferência de números, as
  simulações e os artigos do pacote; e, em 2026-12-08, a seu pedido, redigiu com o skill
  voz-provete os parágrafos do caso 2 em 2.6 e 3.2). Atualizar também o intervalo de datas do
  `_ai.qmd` (hoje termina em 2026-11-18).
- Figuras a fazer em `paper/figures.R`:
  - Fig. 1 (conceitual): sai da Fig. 1 atual (modelo);
  - Fig. 2 (fluxo);
  - Fig. 3 (recuperação no caso 1);
  - Fig. 4 (caso Benício, três painéis; ver D8).
  - Saem do texto a Fig. 3 atual (replicações) e a Fig. 4 atual (amplitude e resgate).

## Decisões em aberto

| | Decisão | Recomendação |
|:--|:--|:--|
| D1 | Afirmar que pacotes de ABC em comunidades não têm evolução de traços | Só depois de uma busca sistemática |
| D2 | Validação no texto | Duas frases e Tabela S1 |
| D3 | Ilustração de amplitude e resgate | Uma frase com remissão, sem figura |
| D4 | Modelo com nicho que evolui no caso dos anuros | Decidido (b): caso 2 com nicho fixo; análise com nicho que evolui no SI e numa frase |
| D5 | Os dados do `anurans` vêm do trabalho de campo de L. B. C. Menezes para o capítulo 1 de uma dissertação de mestrado (Menezes, Severgnini & Provete, não publicado; `?anurans`). Pela memória do projeto, deve ser o capítulo do Leandro que vai para a Ecol Lett, com depósito no Zenodo 10.5281/zenodo.24432187; confirmar. Usá-los como caso de estudo num artigo de autoria única pede o acordo dos coautores e cuidado para não antecipar resultados do capítulo | Falar com o Leandro antes; citar o depósito no Zenodo; decidir com ele crédito ou coautoria. **Atualização 2026-12-07:** confirmado que o manuscrito do Leandro (Box `2026-Leandro Cap 1`, título "Urban phenotypes are not universal...") usa as mesmas 40 lagoas e já faz ABC-RF de comunidade com o comdynamite (triagem, neutro, prioridade estrita e mista, com detecção imperfeita) e ABC-RF de populações com traços de 982 indivíduos. O caso 2 não pode repetir essas perguntas; ver D7 |
| D7 | O que o caso 2 explora que o capítulo do Leandro não cobre | Ver a seção D7 abaixo; escolher antes de qualquer análise nova |
| D8 | Estudo de caso biogeográfico com Benício et al. (2021) | Decidido em 2026-12-08: estrutura em três partes (identificabilidade, inferência só no separável, PPC como diagnóstico); esqueleto na seção D8 |
| D9 | Onde o caso Benício entra | Decidido em 2026-12-08: substitui o caso 2 (anuros urbanos); anuros no SI ou só na vignette |
| D10 | Casos do texto principal e redação | Decidido em 2026-12-08: Brie (caso 1) e Benício (caso 2); texto completo redigido pela IA com a skill voz-provete em `paper/_body-v2.qmd` e `paper/comdynamite-v2.qmd`, para revisão pesada do autor |
| ~~D6~~ | ~~Dados do exemplo 2~~ | `anurans` (decidido em 2026-12-07) |

## D7: o que o caso 2 pode explorar além do capítulo do Leandro

Lido em 2026-12-07 do `manuscript.qmd` do Leandro (Box `2026-Leandro Cap 1`; sessão
"Manuscript: two-scale ABC of urban pond anurans").

**Já coberto lá (não repetir no artigo do pacote):**
- ABC-RF de comunidade: quatro matrizes de competição (triagem, neutro, prioridade estrita,
  prioridade mista com p_pri), filtro urbano comum, pool de cada cidade restrito às espécies
  registradas, 12 estatísticas de incidência, 3.000 corridas por modelo, quatro conjuntos de
  priors, paisagens nulas (campos gaussianos), PPC e validação cruzada em blocos.
- Detecção imperfeita simulada (duas visitas, p* por espécie). Achado deles: o modelo de
  observação pesa mais que o prior de dispersão.
- ABC-RF de populações com traços (982 indivíduos, 36 espécies): nulo, adaptação local, efeito
  fundador e monopolização; null/fundador vencem, os modelos que seguem o ambiente são
  identificáveis (89%) e recebem pouco apoio.
- Que dado extra separa triagem de prioridade mista: dispersão conhecida e reamostragem no
  tempo quase não ajudam; o erro depende de p_pri.

**Não coberto lá (candidatos para o artigo do pacote):**
- (i) *Competição filogenética e pool regional do GBIF.* O capítulo não usa filogenia nem
  estatísticas filogenéticas, e restringe o pool às espécies registradas (a vignette mostra que
  essa escolha empurra a competição para zero). É o que o caso 2 já tem, e o desajuste do MPD é
  resultado próprio da vignette. Nenhuma análise nova; é o caso 2 atual com nicho fixo (D4 b).
- (ii) *Inferência conjunta nas duas escalas.* O próprio capítulo lista como limitação que a
  ABC de populações condiciona nos modelos de comunidade e usa a incidência duas vezes. Uma
  tabela de referência única, com estatísticas de incidência e de traços simuladas juntas, é a
  integração que o pacote oferece. Pergunta de desenho, sem os dados do Leandro: a amostra de
  indivíduos separa triagem de prioridade mista, onde dispersão e reamostragem falharam? Caberia
  no caso 1 (dados simulados), ao lado da recuperação de G. É análise nova: confirmo o plano
  antes.
  **Feito em 2026-12-07** (`data-raw/abc_joint_scales.R`, roadmap 2zzb; J1–J5 commitadas antes,
  fb11093c). Resultado negativo: os indivíduos não separam triagem de prioridade. Erro SS × PM no
  mundo com nicho que evolui: C 0,249, C+P5 0,244, C+P20 0,244, e mesmo o oráculo (médias e
  variâncias verdadeiras) 0,247; no mundo fixo (controle) 0,224 a 0,232. Falham J1 (queda de 0,5
  ponto, critério 5), J2 e J4 (prioridade fraca, 0,419 para 0,395); J3 (controle) passa. Os
  indivíduos servem aos parâmetros evolutivos: log10 G de R² 0,67–0,69 (só C) para 0,93–0,95
  (C+P5), log10 V_E de ~0 para 0,77–0,81, Ne/N de ~0 para 0,37–0,49. J5 falha só porque C sozinho
  já passa de 0,5, mas aí os ótimos ancestrais entram como traço em `summary_stats()`, o que o
  campo não tem (ressalva post hoc). Uso possível no caso 1: uma frase ou um painel do SI com a
  divisão de trabalho entre as escalas (a comunidade escolhe o modelo de montagem, os indivíduos
  estimam G, V_E e Ne/N), e com o oráculo como prova de que mais amostragem não resolveria. Fica
  para você decidir se entra no texto (D7).
- (iii) *Calibração e ABC sequencial* (`abc_calibrate()`, `abc_sequential()`): não usados lá.
  Já estão no caso 1 (P32/P60); nada a fazer.
- (iv) *Nicho que evolui só com incidência:* feito (D4), vai para o SI.

**Leitura:** (i) mantém o caso 2 distinto do capítulo sem análise nova. (ii) foi rodado em
2026-12-07: negativo para a escolha de modelo e positivo para os parâmetros evolutivos; se
entrar, entra no caso 1 ou no SI. Usar os dados de traços do Leandro no artigo do pacote fica fora, salvo acordo com ele
(D5).

## D8: estudo de caso biogeográfico com Benício et al. (2021)

Proposto em 2026-12-08: refazer as análises separadas do artigo (GeoSSE, LTT, idades de
colonização do DEC, Rao ao longo dos nós, SES MPD/MNTD em três extensões) como um único modelo
gerador inferido por ABC-RF, com uma etapa 0 de identificabilidade em dados simulados antes de
tocar nos dados reais. DAMOCLES fica fora (é o caso do artigo para a AmNat). Dados do Dryad em
CC0, com as árvores do próprio artigo.

**Etapa 0 feita em 2026-12-08** (`data-raw/benicio_unified.R`, roadmap 2zzc). Não passou nos
critérios fixados antes:
- erro entre os 8 modelos 0,586 (critério < 0,30; acaso 0,875);
- marginais: taxa de especiação por região 0,117 (passa), história (origem na costa com dispersão
  assimétrica) 0,377 (perto do acaso), filtro ambiental no interior 0,245;
- recuperação no modelo completo: q do modo reprodutivo R² 0,66 (passa); razão de especiação
  0,23, assimetria de dispersão −0,03, força do filtro 0,45 (falham);
- Pyron e Feng levam ao mesmo modelo (passa), mas isso não basta para a etapa 1.

Os dados reais caem na borda das simulações em MPD total, DR e MPD da costa: o gerador ainda não
reproduz a forma da árvore. Caminhos para você decidir: (a) relatar como limite (com estas
estatísticas, só a diferença de taxa entre regiões é separável); (b) revisar gerador e
estatísticas (por exemplo, estados ancestrais de região e `arrival_ages()`) e repetir a etapa 0
com novos critérios fixados antes; (c) seguir para a etapa 1 só com o fator taxa, com q e f como
parâmetros.

**Etapa 0b (revisão, caminho b) feita em 2026-12-08** (roadmap 2zzd). Pool GeoHiSSE com classes
de taxa ocultas (a forma da árvore real agora cai dentro das simulações) e estatísticas dirigidas
à história e ao filtro; mesmos critérios. Mesmo padrão: erro entre os 8 modelos 0,616; taxa 0,130
(passa), história 0,420, filtro 0,263; recuperação só passa para q (0,64). Leitura: duas versões
do gerador dão o mesmo resultado, então o limite parece estar no desenho do Benício, não no
gerador. O que se separa: especiação dependente da região como fator, mesmo contra
heterogeneidade de taxa oculta (sem estimar a magnitude). O que não se separa: origem na costa com
dispersão assimétrica. Uso possível no artigo: o estudo de caso como teste de identificabilidade
das conclusões biogeográficas de um desenho típico (decisão sua, D8).

**Etapa 1 feita em 2026-12-08** (roadmap 2zze; critérios commitados antes). Dois modelos de taxa,
com história e filtro como incômodos. S1.1 passa (erro 0,108). S1.2: as duas árvores escolhem
especiação maior na costa (0,72 Pyron, 0,67 Feng), como conclui o artigo. S1.3: 11 de 37
estatísticas fora da faixa de 5–95% no PPC (cerca de 4 por acaso), então o modelo não reproduz
bem os dados e a escolha vale condicionada a esse desajuste. Posterior de q (conservação do modo
reprodutivo) na metade de cima do prior; não sustenta conservação forte, mas é interpretação sob
o mesmo desajuste. A direção da taxa já tinha aparecido no B0.3 das etapas 0, então não era cega.
Estrutura possível do caso: (1) o que o desenho separa (0a/0b); (2) inferência só no separável
(etapa 1); (3) o PPC como diagnóstico de onde o modelo falha. Decisão sua (D8).

### Esqueleto do caso Benício (decidido em 2026-12-08: estrutura em três partes)

Fonte de todos os números: `data-raw/benicio_unified.R` e os três `.rds`
(`benicio_unified_stage0.rds`, `_stage0b.rds`, `_stage1.rds`); roadmap 2zzc a 2zze. Nenhuma
referência abaixo está no `.bib` ainda, salvo onde aparece `@Key`.

**Métodos (≈ 350, no lugar de um dos casos; ver ⚖ D9)**

**[PB1] Dados e pergunta.**
- Anuros de 14 áreas protegidas de São Paulo, sete na costa e na Serra do Mar e sete no
  interior, 112 espécies, com as árvores datadas de Pyron e de Feng do próprio artigo
  [CITAR: Benício et al. 2021, J Biogeogr 48:2211–2225, doi:10.1111/jbi.14145; dados Dryad
  doi:10.5061/dryad.sf7m0cg65, CC0].
- As análises separadas do artigo, em uma frase: GeoSSE, LTT, idades de colonização (DEC), Rao
  ao longo dos nós para modos reprodutivos, SES MPD/MNTD em três extensões.
- A pergunta do caso: essas conclusões vêm de um único modelo gerador, e quais delas o desenho
  sustenta?

**[PB2] Gerador.**
- Quatro camadas:
  - pool GeoHiSSE de 248/ρ espécies com 248 mantidas, com duas classes de taxa ocultas
    [CITAR: GeoSSE, Goldberg et al. 2011; GeoHiSSE, Caetano et al. 2018; hisse];
  - modo reprodutivo em três estados por `trait_mk()`;
  - montagem nas 14 áreas reais com filtro contra modos não-poça no interior;
  - detecção (`observe_detection()`).
- Estatísticas tiradas das próprias análises do artigo:
  - DR (`dr_rates()`, @Jetz_2012), γ;
  - parente mais próximo entre regiões;
  - `node_test()` (@Leibold_2010);
  - sinal do modo reprodutivo, MPD/MNTD em três extensões, Jaccard.
- Uma frase sobre o que ficou de fora: colonização tardia como taxa que muda no tempo.

**[PB3] Inferência em três passos, com critérios commitados antes de cada um.**
- (1) Identificabilidade: oito modelos (taxa × história × filtro) em dados simulados, critérios
  B0.1 a B0.3. Uma revisão do gerador (0b) depois da primeira falha, com os mesmos critérios.
- (2) Inferência só no separável: taxa igual contra maior na costa, com história e filtro como
  incômodos (S1.1, S1.2).
- (3) PPC como diagnóstico (S1.3).
- Dizer no texto que o B0.3 já tinha visto a direção nos dados reais.

**Resultados (≈ 350)**

**[PB4] O que o desenho separa.**
- Erro entre os 8 modelos: 0,586 (0a) e 0,616 (0b).
- Marginais:
  - taxa: 0,117 e 0,130;
  - história: 0,377 e 0,420;
  - filtro: 0,245 e 0,263.
- Recuperação: q passa (0,66 e 0,64); razão de taxas, assimetria e filtro não.
- A revisão corrigiu a forma da árvore (MPD total real da borda para dentro da nuvem) e o
  padrão se repetiu.

**[PB5] Inferência restrita.**
- Erro de teste 0,108.
- Especiação maior na costa nas duas árvores: Pyron 0,72, Feng 0,67.
- Posterior de log10 q: −1,70 (−2,67 a −1,04), na metade de cima do prior.
- A razão de taxas entra só como direção.

**[PB6] Onde o modelo falha.**
- 11 de 37 estatísticas fora da faixa de 5–95%: número de espécies, DR do interior e diferença
  de DR, MPD/MNTD da costa, MPD total, Jaccard, proporção de não-poça no interior, parente mais
  próximo da costa para o interior.
- Leitura condicionada: a direção da taxa concorda com o artigo; a conservação forte do modo
  não aparece. As duas valem sob esse desajuste.

**Fig. (nova; candidata a substituir a Fig. 4).** Três painéis, um por passo:
- (a) erro marginal por fator nas etapas 0a e 0b, com a linha de 0,20;
- (b) probabilidade posterior de sA > sB nas duas árvores, com o q posterior contra o prior;
- (c) posição das 37 estatísticas reais na faixa preditiva, com as 11 de fora marcadas.

**SI.** Tabela com B0.1–B0.3 (0a, 0b) e S1.1–S1.3; matriz de confusão dos 8 modelos; lista das
estatísticas.

**Ganchos na Discussão.**
- P29 (desenho antes da coleta): o caso mostra quais conclusões biogeográficas um desenho de 14
  áreas sustenta.
- P31 (desajuste como informação): o PPC aponta DR e estrutura regional como o que o gerador não
  captura.
- P32 (limitações): taxa que muda no tempo fora do gerador; magnitude da razão de taxas não
  estimável.
- Cuidado de tom: o caso não refuta o artigo; mostra o que o desenho permite concluir.

**⚖ D9: onde o caso entra (decidido em 2026-12-08: opção a).** O orçamento comporta dois casos.
- Opção (a), minha recomendação: Benício substitui o caso 2 (anuros urbanos) no texto
  principal. Ele é biogeográfico, como pede a JBI, e evita a sobreposição com o capítulo do
  Leandro (D5/D7). O caso dos anuros vai para o SI ou fica só na vignette.
- Opção (b): três casos, cortando palavras dos outros dois.

## Fora do texto

- Replicações em detalhe.
- Blocos I e K.
- Piloto de NPE, canalização, `natal_site`.
- Blocos espaciais em `abc_cv()`.
- Trabalho para a rOpenSci.

## Arquivo: caso dos anuros urbanos (retirado do texto principal em 2026-12-08, D9)

Conteúdo das seções 2.6 e 3.2 antes da troca, preservado para o SI ou a vignette.

#### (antigo 2.6) Case study 2: anurans of 40 urban ponds (≈ 350)

Fonte: `vignette("abc")` e `data-raw/abc_anurans.R`. Números conferidos em
`vignettes/abc.rds`. Os dados são do trabalho de campo de L. B. C. Menezes (capítulo 1;
`?anurans`): ver ⚖ D5 antes de escrever.

**[P19] Dados.**
- 40 lagoas em duas cidades brasileiras (Campo Grande e São José dos Campos), cerca de 900 km
  uma da outra, tratadas como duas metacomunidades com os mesmos parâmetros.
- Hidrologia e cobertura urbana em 500 m como ambiente.
- Pool regional de cada cidade: anuros de água lêntica registrados no GBIF na ecorregião e a
  até 200 km das lagoas (download com DOI 10.15468/dl.g4gz8u; `?anurans`).
- Os pools são bem maiores que as espécies encontradas, então o modelo precisa explicar quem
  chega e persiste.

**[P20] Modelo e ABC.**
- Seis parâmetros: dispersão, escala do kernel, competição filogenética (`inter_max`), largura
  de nicho, sinal filogenético do nicho (`lambda`), tolerância à cobertura urbana (`q_tol`).
- 10.000 corridas; 200 pseudo-observações; 500 árvores.
- Modelo alternativo sem competição (`inter_max = 0`).
- Ajuste checado com `abc_diagnose()`, `abc_ppc()` (estatísticas filogenéticas deixadas de
  fora) e validação cruzada em blocos espaciais (`abc_cv()`).

**D4: nicho que evolui nos anuros, rodado em 2026-12-07** (`data-raw/abc_anurans_evolution.R`,
`data-raw/abc_anurans_evolution.rds`; hipóteses fixadas antes no commit 7de87b9d; roadmap 2zza;
seção nova na vignette("abc")).
- Desenho: quatro modelos, competição (sim/não) × nicho (fixo/evolui); o que evolui usa
  `evolution_control(genetic_var = G, env_var = 4)`, log10 G ~ U(-1; 2,5); demais priors da
  vignette; 10.000 corridas por modelo, 200 pseudo-observações, 500 árvores (94 min em 16 núcleos).
- As quatro hipóteses falharam:
  - H-E1 (nicho fixo × que evolui distinguível, erro ≤ 0,20): erro out-of-bag 0,36;
  - H-E2 (G recuperável: R² ≥ 0,5 e cobertura 0,85–0,95): R² 0,29, cobertura 0,91;
  - H-E3 (algum modelo com probabilidade ≥ 0,75 nos dados): o maior é competição com nicho que
    evolui, 0,59 (271 de 500 árvores; 218 para competição com nicho fixo);
  - H-E4 (evolução remove o desajuste do MPD, p ≥ 0,05 nas duas cidades): p = 0,000 em Campo
    Grande e 0,008 em São José dos Campos; MNTD segue ajustado (0,42 e 0,60).
- O que se mantém: competição × ausência de competição segue fácil (quase todos os erros entre os
  quatro modelos são entre nicho fixo e que evolui; erro entre os dois grupos ≈ 0,6%, calculado da
  matriz de confusão). inter_max com nicho que evolui: 0,53 (0,30–0,75), contra 0,57 (0,35–0,95)
  com nicho fixo. Recuperação dos outros parâmetros parecida com a da vignette (inter_max 0,94,
  dispersão 0,72, q_tol 0,60).
- Diferença post hoc, sem critério: log dispersão cai para −3,19 (−3,93 a −1,15), contra −1,05
  (−3,55 a −0,62) com nicho fixo.
- Leitura: incidência em 40 lagoas, com estas estatísticas, não informa sobre a evolução do nicho;
  a recuperação e a escolha de modelo mostram isso antes da inferência. Para recuperar G são
  precisos traços ou amostras de indivíduos (o caso 1 mostra R² 0,95 com o traço médio).
- **Decidido em 2026-12-07: opção (b).** O caso 2 fica só com nicho fixo (competição × ausência
  de competição, como na vignette). A análise com nicho que evolui entra no SI (Apêndice S2,
  tabela com H-E1 a H-E4) e numa frase nos Resultados ou na Discussão, que remete ao caso 1
  para o que os traços acrescentam. Nada dela vai para o Abstract nem para as figuras.

---


#### (antigo 3.2) Case study 2 (≈ 400)

**[P25] Recuperação.** (`abc.rds`)
- Competição (`inter_max`): R² 0,94.
- Dispersão: 0,73. Tolerância urbana: 0,69. Largura de nicho: 0,59.
- Escala do kernel: 0,24. `lambda`: 0,00.
- Cobertura de 90% entre 0,91 e 0,95.
- `lambda` não se aprende com incidência em 40 lagoas.

**[P26] Escolha de modelo e posterior.**
- Erro fora da amostra de 0,5%.
- 491 de 500 árvores votam na competição filogenética; probabilidade posterior > 0,99.
- Medianas e intervalos de 90%:
  - `inter_max`: 0,57 (0,35–0,95);
  - log dispersão: −1,05 (−3,55 a −0,62);
  - tolerância: 0,31 (0,04–0,81).

**[P27] Ajuste.**
- O MPD padronizado observado fica abaixo do simulado nas duas cidades: Campo Grande −0,76
  contra mediana 1,02 (p 0,000); São José dos Campos −0,23 contra 1,47 (p 0,028).
- O MNTD padronizado se ajusta.
- Validação cruzada: o MPD foi rejeitado em 3 de 4 blocos; decaimento e composição-ambiente
  em 2 de 4.
- Testes posteriores (`data-raw/abc_colonisation.R`, `abc_conserved_filter.R`):
  - filtro conservado na filogenia não remove o desajuste;
  - colonização limitada (`seed_mean`) reduz o desajuste e a estimativa de competição, sem
    removê-los.
- Ressalva do próprio vignette: a análise ilustra funções, não testa hipóteses sobre esses
  anuros (detecção não modelada).

**Fig. 4 (nova).** Posteriores contra os priors e checagem preditiva do MPD. Pode fundir com a
Fig. 3 para ficar em quatro figuras.

---

