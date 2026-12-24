# Perguntas em aberto que a maquinaria do comdynamite consegue abordar

Levantamento de 2026-12-24. Todas as referências foram conferidas pelo DOI no OpenAlex
(lista ao fim). Quando digo o que um trabalho afirma, me baseio no título e no resumo
indexados, não na leitura do texto completo. As perguntas e o mapeamento para as funções
são propostas nossas, salvo indicação em contrário. Onde o pacote não tem o mecanismo
necessário, a lacuna aparece como **Falta**.

O fio comum vem de Ovaskainen, Rybicki & Abrego (2019): processos diferentes podem gerar o
mesmo padrão, então dados observacionais sozinhos não dão inferência causal indiscutível.
Simular com a verdade conhecida, observar como um ecólogo observaria e inferir de volta é
exatamente o que o pacote faz em cadeia:
`simulate_*` → `observe_detection()` / `sample_individuals()` → `summary_stats()` →
`abc_*` / testes filogenéticos.

---

## 1. Inferência de processos de metacomunidade a partir de padrões

**Contexto.** Thompson et al. (2020) reduziram a dinâmica de metacomunidades a três
processos: resposta densidade-independente ao ambiente, interações densidade-dependentes e
dispersão. Guzman et al. (2022) usaram uma abordagem de "ecólogo virtual" e concluíram que
incluir a mudança temporal em vários padrões de biodiversidade melhora a inferência desses
processos. Leibold et al. (2022) argumentam que as métricas globais (alfa, beta e gama
médias; partição em espaço e ambiente) escondem a variação entre sítios e espécies na
contribuição para a estrutura.

**Perguntas.**

1. Que conjunto mínimo de estatísticas resumo torna identificáveis a largura de nicho, a
   força da competição e a taxa de dispersão? Até que ponto séries temporais curtas (5 a 10
   amostragens) bastam?
   - `simulate_metacommunity()`, `env_space_time()`, `summary_stats()`, `abc_table()`,
     `abc_importance()`, `abc_recovery()`, `abc_cv()`.
   - O fluxo de identificabilidade em `data-raw/` já é o protótipo disso.
2. As estatísticas por sítio e por espécie (a "estrutura interna" de Leibold et al. 2022)
   aumentam o poder de recuperar parâmetros em relação às médias globais?
   - `summary_stats()` (incluir estatísticas por sítio), `abc_importance()`.
3. Qual o custo, em viés e cobertura, de inferir com um modelo errado? Por exemplo, simular
   com competição assimétrica e ajustar com simétrica.
   - `abc_ppc()`, `abc_diagnose()`, `run_scenarios()`.

## 2. Detecção imperfeita e o que ela faz com a inferência

**Contexto.** Guillera-Arroita (2017) revisa como a detecção imperfeita afeta modelos de
distribuição, dinâmica de área e comunidades. Si et al. (2018) mostram que ela também afeta
estimativas de estrutura funcional e filogenética. Royle & Nichols (2003) e Kendall,
Nichols & Hines (1997) dão a base para visitas repetidas e emigração temporária.

**Perguntas.**

4. A detecção imperfeita desloca os SES de MPD e MNTD na mesma direção que a filtragem
   ambiental, ou seja, cria agrupamento filogenético espúrio? E quando a detectabilidade
   tem sinal filogenético?
   - `observe_detection()` com `p` por espécie correlacionado com a árvore (`trait_bm()`),
     `summary_stats()`, `pcps_test()`, `node_test()`.
5. Quantas visitas por sítio são necessárias para que a ABC recupere os parâmetros de
   montagem sem modelar a detecção explicitamente? E quando vale modelá-la?
   - `observe_detection(record = "visits")` (PR #292), `abc_recovery()`.
6. A emigração temporária (disponibilidade < 1) é distinguível da dormência nos dados de
   presença?
   - `observe_detection(step_availability = ...)` × `dormancy_control()`.

## 3. Evolução e montagem de comunidades no espaço

**Contexto.** Urban et al. (2008) propuseram a metacomunidade evolutiva. Urban & De Meester
(2009) mostraram que a adaptação local reforça efeitos de prioridade ("monopolização"), e
De Meester et al. (2016) revisam essa ideia. Vanoverbeke, Urban & De Meester (2015)
descrevem a montagem como uma corrida entre imigração e adaptação. Leibold et al. (2019)
mostram que a evolução local de nicho pode gerar neutralidade regional, e Leibold et al.
(2022, Annu. Rev.) estendem o argumento a várias escalas espaciais. Hart, Turcotte & Levine
(2019) tratam do efeito da evolução rápida na coexistência. Thompson & Fronhofer (2019)
estudam o conflito entre adaptação e dispersão para manter a diversidade sob mudança
ambiental. Govaert et al. (2021) e De Meester et al. (2019) apontam que quase toda a
evidência vem de uma espécie focal ou de experimentos simples.

**Perguntas.**

7. Em que combinações de herdabilidade, dispersão e heterogeneidade ambiental a
   monopolização deixa um rastro detectável nos dados de comunidade, como a beta diversidade
   e a estrutura filogenética?
   - `simulate_evolving_metacommunity()`, `evolution_control()`, `genetic_matrices()`,
     `phylo_beta()`, `summary_stats()`.
   - As replicações de Urban & De Meester (2009) e de Leibold et al. (2019) já estão nos
     artigos do pacote.
8. A ABC consegue distinguir "neutralidade regional evoluída" (Leibold et al. 2019) de
   neutralidade verdadeira, usando só dados de ocorrência e de traits?
   - Comparação de modelos com `abc_choose()`, `abc_cv()`, `drift_test()`,
     `niche_correlation()`.
9. Sob mudança ambiental direcional, como evolução e dispersão interagem para evitar
   extinções quando várias espécies evoluem ao mesmo tempo (Thompson & Fronhofer 2019)?
   - `env_over_time()`, `simulate_evolving_metacommunity()`, `maladaptation()`,
     `persistence()`, `population_shifts()`.
10. A evolução rápida estabiliza ou desestabiliza a coexistência? Medir isso com a
    decomposição de Ellner et al. (2019) em vez de só contar espécies.
    - `simulate_evolving_metacommunity()` com e sem evolução.
    - **Falta** uma decomposição da coexistência (mecanismos de Chesson) que aceite
      evolução: `storage_effect()` só mede o efeito de armazenamento e recusa runs com
      `evolution`.

## 4. Dormência, banco de sementes e efeito de armazenamento

**Contexto.** Chesson (1994, 2000) formalizou o efeito de armazenamento. Ellner, Snyder &
Adler (2016) mostram como quantificá-lo por simulação, e Ellner et al. (2019) ampliam a
teoria para aplicações empíricas. Wisnoski, Leibold & Lennon (2019) propõem tratar a
dormência como dispersão no tempo dentro da metacomunidade. Wisnoski & Shoemaker (2022)
mostram efeitos interativos de competição, dispersão e dormência na diversidade. Hart,
Usinowicz & Levine (2017) discutem as escalas espaciais da coexistência.

**Perguntas.**

11. Dispersão no espaço e dispersão no tempo (dormência) são substitutas ou
    complementares para manter a diversidade gama? Como isso muda com a autocorrelação
    temporal do ambiente?
    - `dormancy_control()`, `env_seasonal()`, `env_space_time()`, `storage_effect()`.
12. O efeito de armazenamento temporal e o espacial têm assinaturas separáveis nos padrões
    de beta diversidade temporal?
    - `storage_effect()`, `turnover_rates()`, `temporal_null()`.
13. A dormência, ao tamponar a seleção, desacelera a adaptação local e com isso enfraquece
    a monopolização?
    - `dormancy_control()` combinado com `evolution_control()`. Proposta nossa, não
      encontrei trabalho que teste isso diretamente.

## 5. Redes dendríticas (rios)

**Contexto.** Tonkin et al. (2017) sintetizam o papel da dispersão nas metacomunidades de
rios. Tonkin, Heino & Altermatt (2017) e Altermatt (2013) tratam de rios como redes.
Carrara et al. (2012) mostraram experimentalmente que a conectividade dendrítica controla
os padrões de biodiversidade, e Muneepeerakul et al. (2008) mostraram que modelos neutros de
metacomunidade na rede predizem padrões de diversidade de peixes.

**Perguntas.**

14. Como o modo de dispersão (só pela corrente, pela corrente e contra ela, ou por terra)
    interage com a posição na rede para gerar o gradiente de diversidade entre cabeceira e
    foz? E isso é recuperável por ABC?
    - `landscape_river()`, `river_network()`, `env_river()`, `river_covariance()`,
      `dispersal_kernel()`, `abc_*`.
15. Os pulsos de cheia, como perturbação e conectividade temporária, deixam rastro na
    estrutura filogenética das cabeceiras?
    - `river_floods()`, `env_pulse()`, `phylo_beta_test()`.
16. Adaptação local ao longo de uma rede dendrítica: as cabeceiras isoladas monopolizam
    mais?
    - Une as seções 3 e 5: `landscape_river()` com `simulate_evolving_metacommunity()`.

## 6. Estrutura filogenética e funcional como evidência de montagem

**Contexto.** Kraft et al. (2007) mostraram por simulação que a estrutura filogenética
depende da evolução dos traits. Mayfield & Levine (2010) mostraram que a exclusão
competitiva pode gerar agrupamento, e não só dispersão filogenética. Cadotte & Tucker
(2017) questionam a inferência de filtragem ambiental. Gerhold et al. (2015) defendem que
os padrões filogenéticos não são proxies dos mecanismos de montagem, mas são úteis por
outras razões. Gerhold et al. (2018) argumentam que o passado profundo controla a
estrutura filogenética local. Cadotte et al. (2019) revisam a congruência entre inferências
com traits e com filogenia. Pigot & Etienne (2015) propõem um modelo nulo dinâmico.

**Perguntas.**

17. Taxas de erro tipo I e poder de cada teste (SES MPD/MNTD, PCPS, PCC, node test, phylo
    beta, gradientes de traits) sob cenários com a verdade conhecida, cruzando modo de
    evolução do trait (BM, OU, Mk), competição e filtragem.
    - `trait_bm()`, `trait_ou()`, `trait_mk()`, `simulate_metacommunity()`, `pcps_test()`,
      `pcc_test()`, `node_test()`, `phylo_beta_test()`, `trait_gradient_test()`,
      `run_scenarios()`.
    - É o núcleo de `evaluating-methods.Rmd`. Falta estender o desenho fatorial.
18. Quando competição com hierarquia de aptidão (Mayfield & Levine 2010) gera agrupamento,
    algum dos testes distingue isso de filtragem?
    - `competition_matrix()` com assimetria ligada ao trait.
19. Traits e filogenia levam a inferências congruentes (Cadotte et al. 2019)? Em que
    regimes de sinal filogenético eles divergem?
    - `trait_gradient_phylo()`, `trait_partition()`, `summary_stats()`.
20. Quanto da estrutura filogenética local vem da história regional (especiação e
    colonização) e quanto da montagem ecológica atual (Gerhold et al. 2018)?
    - `region_pool()`, `colonisation_history()`, `arrival_ages()`, `range_history()`,
      `simulate_damocles()`.

## 7. Especiação dentro da metacomunidade

**Contexto.** Hubert et al. (2015) revisam modelos de especiação em metacomunidades e suas
implicações para a teoria de diversificação. Pontarp et al. (2019, TREE) defendem modelos
mecanísticos eco-evolutivos para explicar o gradiente latitudinal, e Pontarp, Brännström &
Petchey (2019, MEE) usam esses modelos com ABC para inferir processos de montagem. Cabral,
Valente & Hartig (2017) discutem os modelos mecanísticos em macroecologia.

**Perguntas.**

21. A persistência metapopulacional prediz a taxa de especiação quando a árvore emerge da
    própria dinâmica?
    - `simulate_evolving_metacommunity()` com `speciation_control()`, `persistence()`,
      `dr_rates()`, `tip_history_metrics()`.
    - Já implementado (fases 1 a 3 de `dev/plano-especiacao.md`); faltam a comparação com
      gen3sis e MESS e os experimentos.
22. A montagem local deixa assinatura nas taxas de evolução de traits entre espécies?
    - `trait_rates()`, `history_rates()`, `rate_matrix()`.
23. O DAMOCLES ajustado a dados gerados por uma metacomunidade com especiação recupera as
    taxas reais de colonização e extinção local?
    - `simulate_*` com especiação → `damocles_fit()` / `damocles_lrt()` / `damocles_test()`.

## 8. Metacomunidades multitróficas

**Contexto.** Guzman et al. (2019) propõem estender a teoria de metacomunidades a vários
níveis tróficos. Segar et al. (2020) revisam o papel da evolução na estrutura de redes
ecológicas.

**Perguntas.**

24. Diferenças na escala de dispersão entre níveis tróficos (predadores dispersam mais
    longe que presas) alteram a beta diversidade de cada nível e o acoplamento entre eles?
    - `food_web_dynamics()`, `trophic_control()`, `trophic_stats()`, `dispersal_kernel()`.
25. A evolução de traits de presas e predadores reorganiza a rede ao longo do gradiente
    espacial?
    - `trophic_control(trait_attack = ...)` com `evolution_control()` em
      `simulate_metacommunity()` (experimental), `trophic_stats()`, `partner_turnover()`.
    - `food_web_dynamics()` faz a coevolução de três níveis num só sítio.

## 9. Eco-evolução urbana

**Contexto.** Alberti et al. (2017) documentam sinais globais de mudança fenotípica em
populações urbanas. Alberti et al. (2020) discutem a complexidade das dinâmicas
eco-evolutivas urbanas, em que a cidade muda ao mesmo tempo os atores e o palco.

**Perguntas.**

26. A urbanização filtra espécies por traits ou seleciona traits dentro das espécies? Os
    dois deixam assinaturas distintas na variância intra e interespecífica de traits ao
    longo do gradiente?
    - Artigo do gradiente urbano, `trait_partition()`, `trait_flex()`,
      `simulate_individuals()`, `sample_individuals()`.
27. Fragmentação urbana (menos dispersão) mais seleção forte: em que regime a evolução
    local resgata espécies que a filtragem eliminaria?
    - `landscape_points()`, `evolution_control()`, `persistence()`.

## 10. Métodos de inferência por simulação

**Contexto.** Csilléry et al. (2010) e Lintusaari et al. (2017) revisam a ABC na prática.
Pudlo et al. (2016) e Raynal et al. (2019) propõem florestas aleatórias para escolha de
modelos e para estimar parâmetros. Ruffley et al. (2019) aplicam random forest com ABC a
modelos de montagem mediada por traits, e van der Plas et al. (2015) estimam a importância
relativa de processos de montagem com uma abordagem de modelagem.

**Perguntas.**

28. Para modelos de metacomunidade, a ABC com random forest e a inferência neural (NPE)
    diferem na cobertura dos intervalos? Com quantas simulações cada uma se estabiliza?
    - `abc_fit()`, `abc_sequential()`, `abc_calibrate()`, `abc_recovery()`.
    - Os estudos de NPE em `data-raw/` são o ponto de partida.
29. Validação cruzada espacial: os parâmetros inferidos numa região transferem para outra?
    - `spatial_folds()`, `fold_summarise()`.

---

## Ranqueamento por prioridade (2026-12-24)

Notas de 1 a 5, atribuídas por mim. Não vêm de dados de citação: são um julgamento para
discutir, não uma medida.

- **R (retorno):** impacto provável da publicação, pesando novidade em relação à literatura
  levantada acima e o tamanho do público.
- **E (esforço):** quanto falta construir. 1 quer dizer que as funções e um fluxo em
  `data-raw/` já existem; 5 quer dizer função nova e muita computação.
- **K (risco):** chance de o resultado ser nulo, não identificável ou pouco interessante.

Escore = R × (6 − K) / E, que favorece retorno alto com risco e esforço baixos (ROI). Um
resultado negativo bem feito ainda é publicável. O risco mede a chance de não haver artigo,
não a de a hipótese falhar.

| # | Pergunta (resumo) | R | E | K | Escore | Observação |
|---|---|---|---|---|---|---|
| 4 | Detecção com sinal filogenético gera agrupamento espúrio? | 4 | 2 | 2 | 8,0 | Depende da #322, que é pequena; público amplo (todo mundo usa SES) |
| 18 | Competição com hierarquia de aptidão vs filtragem: algum teste distingue? | 4 | 2 | 2 | 8,0 | Mayfield & Levine (2010) muito citado; tudo já existe |
| 1 | Estatísticas mínimas para identificar nicho, competição e dispersão | 4 | 2 | 2 | 8,0 | `abc_identifiability.R` já é o protótipo |
| 17 | Erro tipo I e poder dos testes filogenéticos, desenho fatorial | 4 | 3 | 1 | 6,7 | Sempre gera resultado; custo é computação |
| 3 | Custo de inferir com o modelo errado | 3 | 2 | 2 | 6,0 | Pode entrar no artigo da pergunta 1 |
| 5 | Quantas visitas a ABC precisa | 3 | 2 | 2 | 6,0 | `abc_detection.R` e `record = "visits"` já existem |
| 11 | Dispersão no espaço vs no tempo: substitutas ou complementares? | 3 | 2 | 2 | 6,0 | Wisnoski & Shoemaker (2022) já cobrem parte |
| 13 | Dormência enfraquece a monopolização? | 4 | 2 | 3 | 6,0 | Não achei teste direto; ideia nova |
| 14 | Modo de dispersão em rios e recuperação por ABC | 3 | 2 | 2 | 6,0 | Tema muito estudado; novidade é a ABC |
| 16 | Cabeceiras isoladas monopolizam mais? | 4 | 2 | 3 | 6,0 | Junta duas literaturas grandes |
| 19 | Traits e filogenia dão inferências congruentes? | 3 | 2 | 2 | 6,0 | Complementa a 17 |
| 23 | DAMOCLES recupera taxas com especiação endógena? | 3 | 2 | 2 | 6,0 | Validação de método |
| 28 | RF-ABC vs NPE: cobertura e número de simulações | 3 | 2 | 2 | 6,0 | Pilotos de NPE em `data-raw/` |
| 2 | Estatísticas por sítio e espécie melhoram a inferência? | 3 | 2 | 3 | 4,5 | Pode não ter ganho |
| 9 | Evolução × dispersão sob mudança direcional | 3 | 2 | 3 | 4,5 | Thompson & Fronhofer (2019) já fizeram o essencial |
| 24 | Escala de dispersão por nível trófico e beta | 3 | 2 | 3 | 4,5 | |
| 27 | Resgate evolutivo em cidade fragmentada | 3 | 2 | 3 | 4,5 | |
| 7 | Monopolização deixa rastro nos dados? | 4 | 3 | 3 | 4,0 | |
| 26 | Urbanização filtra espécies ou seleciona traits? | 4 | 3 | 3 | 4,0 | Pede simulação individual, que é mais cara |
| 10 | Evolução rápida e mecanismos de coexistência | 5 | 4 | 3 | 3,8 | Depende da #321, que é grande |
| 8 | Neutralidade regional evoluída vs verdadeira | 5 | 3 | 4 | 3,3 | Provavelmente pouco identificável, mas o resultado negativo também interessa |
| 21 | Persistência prediz especiação? | 5 | 3 | 4 | 3,3 | A validação 3 deu ρ ≈ 0 (`dev/plano-especiacao.md`); existe `januario_power.R` |
| 6 | Emigração temporária vs dormência | 2 | 2 | 3 | 3,0 | |
| 29 | Transferência entre regiões | 2 | 2 | 3 | 3,0 | |
| 22 | Montagem deixa rastro nas taxas de traits? | 4 | 3 | 4 | 2,7 | |
| 12 | Armazenamento temporal vs espacial na beta | 3 | 3 | 4 | 2,0 | |
| 15 | Cheias e estrutura filogenética | 2 | 2 | 4 | 2,0 | |
| 20 | Passado profundo vs montagem atual | 4 | 4 | 4 | 2,0 | |
| 25 | Coevolução reorganiza a rede trófica? | 3 | 3 | 4 | 2,0 | `trait_attack` ainda experimental |

### Pacotes de artigo

Algumas perguntas rendem mais juntas do que separadas:

- **A. Confiabilidade dos testes filogenéticos** (4 + 17 + 18 + 19): um único desenho
  fatorial com a verdade conhecida, cruzando modo de evolução do trait, competição
  hierárquica, filtragem e detecção. É o de maior ROI e o mais perto de pronto
  (`evaluating-methods.Rmd`).
- **B. O que dá para inferir de dados de metacomunidade** (1 + 2 + 3 + 5 + 28): artigo de
  métodos de ABC em cima dos estudos em `data-raw/`.
- **C. Monopolização no espaço e no tempo** (7 + 13 + 16): o artigo eco-evolutivo com a
  ideia mais nova (dormência e cabeceiras), de risco médio.
- **D. Apostas de alto retorno** (8, 10, 21): fazer depois de A e B, ou como projeto de
  aluno, porque o risco é alto.

## Lacunas da maquinaria (síntese)

Conferidas no código em 2026-12-24.

- Decomposição da coexistência no estilo Chesson e Ellner além do efeito de armazenamento (#321),
  e que aceite runs com `evolution` (pergunta 10).
- Detectabilidade com sinal filogenético: hoje é preciso montar o vetor nomeado de
  `detection` por espécie à mão (pergunta 4; #322).

Duas lacunas da primeira versão deste arquivo não existiam:

- A especiação endógena, com a árvore emergindo da dinâmica, já está em
  `simulate_evolving_metacommunity()` com `speciation_control()`.
- A evolução de traits em redes tróficas já está em `trophic_control(trait_attack = ...)`
  (experimental).

## Referências (conferidas pelo DOI no OpenAlex)

- Alberti, M. et al. 2017. Global urban signatures of phenotypic change in animal and plant
  populations. PNAS. doi:10.1073/pnas.1606034114
- Alberti, M. et al. 2020. The complexity of urban eco-evolutionary dynamics. BioScience.
  doi:10.1093/biosci/biaa079
- Altermatt, F. 2013. Diversity in riverine metacommunities: a network perspective. Aquatic
  Ecology. doi:10.1007/s10452-013-9450-3
- Cabral, J. S., Valente, L. & Hartig, F. 2017. Mechanistic simulation models in
  macroecology and biogeography: state-of-art and prospects. Ecography.
  doi:10.1111/ecog.02480
- Cadotte, M. W. & Tucker, C. M. 2017. Should environmental filtering be abandoned? Trends
  Ecol. Evol. doi:10.1016/j.tree.2017.03.004
- Cadotte, M. W., Carboni, M., Si, X. & Tatsumi, S. 2019. Do traits and phylogeny support
  congruent community diversity patterns and assembly inferences? J. Ecol.
  doi:10.1111/1365-2745.13247
- Carrara, F. et al. 2012. Dendritic connectivity controls biodiversity patterns in
  experimental metacommunities. PNAS. doi:10.1073/pnas.1119651109
- Chesson, P. 1994. Multispecies competition in variable environments. Theor. Popul. Biol.
  doi:10.1006/tpbi.1994.1013
- Chesson, P. 2000. Mechanisms of maintenance of species diversity. Annu. Rev. Ecol. Syst.
  doi:10.1146/annurev.ecolsys.31.1.343
- Csilléry, K., Blum, M. G. B., Gaggiotti, O. E. & François, O. 2010. Approximate Bayesian
  Computation (ABC) in practice. Trends Ecol. Evol. doi:10.1016/j.tree.2010.04.001
- De Meester, L. et al. 2016. Evolving perspectives on monopolization and priority effects.
  Trends Ecol. Evol. doi:10.1016/j.tree.2015.12.009
- De Meester, L. et al. 2019. Analysing eco-evolutionary dynamics: the challenging
  complexity of the real world. Funct. Ecol. doi:10.1111/1365-2435.13261
- Ellner, S. P., Snyder, R. E. & Adler, P. B. 2016. How to quantify the temporal storage
  effect using simulations instead of math. Ecol. Lett. doi:10.1111/ele.12672
- Ellner, S. P., Snyder, R. E., Adler, P. B. & Hooker, G. 2019. An expanded modern
  coexistence theory for empirical applications. Ecol. Lett. doi:10.1111/ele.13159
  (o OpenAlex registra o ano como 2018, data da versão online)
- Gerhold, P. et al. 2015. Phylogenetic patterns are not proxies of community assembly
  mechanisms (they are far better). Funct. Ecol. doi:10.1111/1365-2435.12425
- Gerhold, P. et al. 2018. The deep past controls the phylogenetic structure of present,
  local communities. Annu. Rev. Ecol. Evol. Syst. doi:10.1146/annurev-ecolsys-110617-062348
- Govaert, L. et al. 2021. Integrating fundamental processes to understand
  eco-evolutionary community dynamics and patterns. Funct. Ecol. doi:10.1111/1365-2435.13880
- Guillera-Arroita, G. 2017. Modelling of species distributions, range dynamics and
  communities under imperfect detection: advances, challenges and opportunities. Ecography.
  doi:10.1111/ecog.02445
- Guzman, L. M. et al. 2019. Towards a multi-trophic extension of metacommunity ecology.
  Ecol. Lett. doi:10.1111/ele.13162
- Guzman, L. M. et al. 2022. Accounting for temporal change in multiple biodiversity
  patterns improves the inference of metacommunity processes. Ecology. doi:10.1002/ecy.3683
- Hart, S. P., Usinowicz, J. & Levine, J. M. 2017. The spatial scales of species
  coexistence. Nat. Ecol. Evol. doi:10.1038/s41559-017-0230-7
- Hart, S. P., Turcotte, M. M. & Levine, J. M. 2019. Effects of rapid evolution on species
  coexistence. PNAS. doi:10.1073/pnas.1816298116
- Hubert, N., Calcagno, V., Etienne, R. S. & Mouquet, N. 2015. Metacommunity speciation
  models and their implications for diversification theory. Ecol. Lett.
  doi:10.1111/ele.12458
- Kendall, W. L., Nichols, J. D. & Hines, J. E. 1997. Estimating temporary emigration using
  capture–recapture data with Pollock's robust design. Ecology.
  doi:10.1890/0012-9658(1997)078[0563:ETEUCR]2.0.CO;2
- Kraft, N. J. B., Cornwell, W. K., Webb, C. O. & Ackerly, D. D. 2007. Trait evolution,
  community assembly, and the phylogenetic structure of ecological communities. Am. Nat.
  doi:10.1086/519400
- Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A. & Vanoverbeke, J. 2019.
  Regional neutrality evolves through local adaptive niche evolution. PNAS.
  doi:10.1073/pnas.1808615116
- Leibold, M. A. et al. 2022. The internal structure of metacommunities. Oikos.
  doi:10.1111/oik.08618
- Leibold, M. A., Govaert, L., Loeuille, N., De Meester, L. & Urban, M. C. 2022. Evolution
  and community assembly across spatial scales. Annu. Rev. Ecol. Evol. Syst.
  doi:10.1146/annurev-ecolsys-102220-024934
- Lintusaari, J. et al. 2017. Fundamentals and recent developments in Approximate Bayesian
  Computation. Syst. Biol. doi:10.1093/sysbio/syw077
- Mayfield, M. M. & Levine, J. M. 2010. Opposing effects of competitive exclusion on the
  phylogenetic structure of communities. Ecol. Lett. doi:10.1111/j.1461-0248.2010.01509.x
- Muneepeerakul, R. et al. 2008. Neutral metacommunity models predict fish diversity
  patterns in Mississippi–Missouri basin. Nature. doi:10.1038/nature06813
- Ovaskainen, O., Rybicki, J. & Abrego, N. 2019. What can observational data reveal about
  metacommunity processes? Ecography. doi:10.1111/ecog.04444
- Pigot, A. L. & Etienne, R. S. 2015. A new dynamic null model for phylogenetic community
  structure. Ecol. Lett. doi:10.1111/ele.12395
- Pontarp, M. et al. 2019. The latitudinal diversity gradient: novel understanding through
  mechanistic eco-evolutionary models. Trends Ecol. Evol. doi:10.1016/j.tree.2018.11.009
- Pontarp, M., Brännström, Å. & Petchey, O. L. 2019. Inferring community assembly processes
  from macroscopic patterns using dynamic eco-evolutionary models and Approximate Bayesian
  Computation (ABC). Methods Ecol. Evol. doi:10.1111/2041-210X.13129
- Pudlo, P. et al. 2016. Reliable ABC model choice via random forests. Bioinformatics.
  doi:10.1093/bioinformatics/btv684
- Raynal, L. et al. 2019. ABC random forests for Bayesian parameter inference.
  Bioinformatics. doi:10.1093/bioinformatics/bty867
- Royle, J. A. & Nichols, J. D. 2003. Estimating abundance from repeated presence–absence
  data or point counts. Ecology. doi:10.1890/0012-9658(2003)084[0777:EAFRPA]2.0.CO;2
- Ruffley, M. et al. 2019. Identifying models of trait-mediated community assembly using
  random forests and approximate Bayesian computation. Ecol. Evol. doi:10.1002/ece3.5773
- Segar, S. T. et al. 2020. The role of evolution in shaping ecological networks. Trends
  Ecol. Evol. doi:10.1016/j.tree.2020.01.004
- Si, X. et al. 2018. The importance of accounting for imperfect detection when estimating
  functional and phylogenetic community structure. Ecology. doi:10.1002/ecy.2438
- Thompson, P. L. & Fronhofer, E. A. 2019. The conflict between adaptation and dispersal
  for maintaining biodiversity in changing environments. PNAS. doi:10.1073/pnas.1911796116
- Thompson, P. L. et al. 2020. A process-based metacommunity framework linking local and
  regional scale community ecology. Ecol. Lett. doi:10.1111/ele.13568
- Tonkin, J. D. et al. 2017. The role of dispersal in river network metacommunities:
  patterns, processes, and pathways. Freshw. Biol. doi:10.1111/fwb.13037
- Tonkin, J. D., Heino, J. & Altermatt, F. 2017. Metacommunities in river networks: the
  importance of network structure and connectivity on patterns and processes. Freshw. Biol.
  doi:10.1111/fwb.13045
- Urban, M. C. et al. 2008. The evolutionary ecology of metacommunities. Trends Ecol. Evol.
  doi:10.1016/j.tree.2008.02.007
- Urban, M. C. & De Meester, L. 2009. Community monopolization: local adaptation enhances
  priority effects in an evolving metacommunity. Proc. R. Soc. B. doi:10.1098/rspb.2009.1382
- van der Plas, F. et al. 2015. A new modeling approach estimates the relative importance
  of different community assembly processes. Ecology. doi:10.1890/14-0454.1
- Vanoverbeke, J., Urban, M. C. & De Meester, L. 2015. Community assembly is a race between
  immigration and adaptation: eco-evolutionary interactions across spatial scales.
  Ecography. doi:10.1111/ecog.01394
- Wisnoski, N. I., Leibold, M. A. & Lennon, J. T. 2019. Dormancy in metacommunities. Am.
  Nat. doi:10.1086/704168
- Wisnoski, N. I. & Shoemaker, L. G. 2022. Seed banks alter metacommunity diversity: the
  interactive effects of competition, dispersal and dormancy. Ecol. Lett.
  doi:10.1111/ele.13944 (o OpenAlex registra o ano como 2021)
