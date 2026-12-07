# Esqueleto da versão 2 do manuscrito (JBI, Methods and Tools)

Preparado em 2026-12-07 sobre o pacote na 0.16.0 (DOI 10.5281/zenodo.24947836) e o `main` em
desenvolvimento (0.16.0.9000). Este arquivo complementa `paper/mapa-alteracoes.md`: o mapa diz
o que mudou parágrafo por parágrafo; este propõe a nova estrutura.

**Como usar.** Cada bloco `[P#]` é um parágrafo a escrever. Os tópicos dizem o que o
parágrafo precisa conter (afirmação, números, fonte), não como dizer. Não há prosa pronta: o
texto em inglês é seu. As tabelas vêm como conteúdo (células curtas, em inglês) porque são
dados; reescreva à vontade. Chaves `@Key` existem em `paper/references.bib`; `[CITAR: ...]`
marca referências que ainda não estão no `.bib` e que precisam ser conferidas antes de entrar.

**Orçamento.** Limite de 6000 palavras. Alvo por seção entre parênteses; soma ≈ 5900.

**Decisões em aberto** (marcadas ao longo do texto como ⚖ D1–D6; resumo no fim).

---

## Title

- ⚖ D1. O título atual diz "under evolutionary quantitative genetic models". O pacote agora
  tem dois motores: o de populações (genética quantitativa) e `simulate_individuals()` (IBM,
  0.15.0). Opções: manter o título (o IBM entra como motor de referência, que testa a
  aproximação); ou nomear os dois níveis de descrição. Recomendação: manter o foco no motor
  quantitativo e apresentar o IBM como a ferramenta que diz quando a aproximação basta. É uma
  contribuição metodológica nova e honesta, e evita reescrever a introdução inteira.

---

## Introduction (≈ 600)

**[P1] Processos de montagem.** Mantém o P1 atual (arquétipos de metacomunidade;
@leibold2004metacommunity; @leibold2018metacommunity; @Thompson_2020). Sem mudança de
conteúdo; só cortar, se precisar de palavras.

**[P2] Duas tradições.** Mantém: IBMs com loci, uma pergunta por vez (@Urban_2009;
@Leibold_2019); modelos de tempo profundo (@Hagen_2021; @Cabral_2019). Acrescentar o que
faltava: os resultados dos IBMs dependem da demografia e de como a variância genética surge e
se perde, e raramente se sabe se uma aproximação por populações daria o mesmo resultado.
Essa é a ponte para o gancho novo (ver P3).

**[P3] A lacuna.** Hoje: falta um modelo rápido, com muitas espécies que se adaptam,
derivam, trocam genes e especiam, acoplado à inferência. Novo: falta também uma forma de
saber quando essa aproximação reproduz o modelo com indivíduos. Pôr os dois motores no
mesmo pacote, com as mesmas entradas e saídas (`mc_sim`), permite rodar o mesmo cenário nos
dois níveis. Afirmação de novidade com escopo restrito (sem "the first"; ver memória de
posicionamento): framework modular, no sentido de @cabral2017mechanistic.

**[P4] Objetivo.** Avaliar o pacote de quatro formas (era três): (i) expectativas analíticas
e modelos de referência; (ii) replicação de modelos publicados, com critérios fixados antes de
rodar; (iii) comparação entre os dois motores no mesmo modelo; (iv) recuperação de parâmetros
por ABC. Ilustração e aplicação a dados de anuros (⚖ D3, D5).

---

## Materials and Methods (≈ 2000)

### Two engines (era "Population dynamics")

**[P5] Motor de populações.** Base @Thompson_2020 / mcomsimr (@Thompson_mcomsimr), como hoje.
Acrescentar o que mudou desde a v0.9.0 e importa para o texto:
- `immigration = "multinomial"`, recomendado para dispersão baixa, ambiente que muda no tempo
  e persistência de longo prazo (0.10.0).
- `immigrant_selection = "two_class"` (0.16.0): residentes e imigrantes com médias próprias
  até a seleção. Isso responde à diferença de 6% entre os motores (P30).
- Tudo devolve um objeto `mc_sim` lido pelas mesmas funções de análise.

**[P6, novo] Motor individual: `simulate_individuals()` (0.15.0, ampliado em 0.16.0).**
- Cada indivíduo tem microsite, espécie, valor reprodutivo e fenótipo; R puro (o protótipo
  em IBMPopSim foi mais lento e exigia compilador: `data-raw/ibm_prototype_ibmpopsim.R`).
- Ciclo de vida em `individual_control()`:
  - seleção na sobrevivência, com a demografia de @Leibold_2019 (gerações sobrepostas,
    nascimentos que caem com a lotação, variação de microsite);
  - ou seleção na fecundidade com loteria, ou na viabilidade (`recruitment = "viability"`);
  - herança sexual ou clonal.
- Genética: modelo infinitesimal (`genetic_var`, `env_var`, `mutation_var`) ou loci diploides
  explícitos com mutação (`loci`), com pleiotropia e variação existente (`frequency`).
  `loci_effects_for_G()` constrói efeitos que dão uma matriz G alvo.
- Plasticidade (`"developmental"`, `"labile"`, `"natal"`) e canalização (0.16.0).
- ⚖ D4: quanto detalhar. Sugestão: uma frase por grupo de opções, com remissão ao artigo
  `validation-individuals`. Canalização, `natal_site` e erro de medida ficam fora do texto, ou
  numa linha da Table 1.

**Table 1 (atualizar).** Linhas propostas (conteúdo; reescreva):

| Component | What it adds | Main functions and arguments |
|:--|:--|:--|
| Population dynamics | Growth by niche match, competition, dispersal, drift; lottery recruitment and overlapping generations | `simulate_metacommunity()`, `landscape_grid()`, `competition_matrix()` |
| Individuals | Individuals in microsites; selection on survival, fecundity or viability; sexual or clonal inheritance | `simulate_individuals()`, `individual_control()` |
| Quantitative genetics | Selection, drift, gene flow, founders, plasticity, one or several traits; immigrants selected as a class | `evolution_control()`, `genetic_matrices()` |
| Genetic variance | Constant G; variance per population built by mutation and eroded by drift and selection (clonal or sexual); few loci of large effect | `mutation_var`, `variance_selection`, `loci`, `loci_effects_for_G()` |
| Speciation | Point mutation, fission, geographic and ecological modes; protracted completion | `simulate_evolving_metacommunity()`, `speciation_control()` |
| Time and landscapes | Environments that drift, warm, pulse or cycle; dispersal that varies in amount and direction, also with speciation; river networks | `env_over_time()`, `env_pulse()`, `env_seasonal()`, `dispersal_time`, `kernels`, `river_network()` |
| Outputs | Maladaptation, persistence, divergence under drift, eco-evolutionary partition of trait change, history of ranges | `maladaptation()`, `persistence()`, `drift_test()`, `trait_change()`, `range_history()` |
| Inference | ABC with random forests: model choice, estimation, calibration of intervals, sequential rounds; statistics from individuals | `abc_table()`, `abc_choose()`, `abc_fit()`, `abc_calibrate()`, `abc_sequential()`, `population_stats()` |

(⚖ D2: se McPeek 2024 e Livingston 2017 entrarem na Table 2, acrescentar uma linha
"Trophic modules and dispersal behaviour": `trophic_control()`, `dispersal_rule`,
`dispersal_lineages()`.)

### Quantitative genetics

**[P7] Equação e deriva.** Mantém a equação atual (L33–35) e a deriva G/Ne (@Lande_1976;
@Lande_1979).

**[P8] Várias características.** Mantém; acrescentar a correlação entre eixos do nicho
(`niche_correlation()`, Ω = D R D; 0.10.0), agora também com evolução e especiação.

**[P9] Variância genética.** Hoje: G constante por padrão; `mutation_var`;
`variance_selection`. Acrescentar:
- `variance_selection = "sexual"`: redução de Bulmer guardada como desequilíbrio de ligação,
  que a recombinação reduz à metade a cada geração [CITAR: Bulmer 1971, Am Nat 105:201–211,
  doi 10.1086/282718; está nas referências do artigo de Leibold, falta no `.bib`].
- `loci`: poucos loci de efeito grande, seleção pela fórmula de Wright [CITAR: Wright 1937;
  conferir a referência exata no artigo `replication-leibold` antes de citar].
- Ressalva: não há ligação física entre loci (recombinação livre).

**Fig. 1 (modelo).** Atualizar para mostrar os dois motores lado a lado, com as entradas
comuns e o objeto `mc_sim`. Isso depende da D1.

### Speciation (≈ 250)

**[P10–P11]** Mantém P26–P27. Acrescentar uma frase: dispersão no tempo, `kernel_group` e
filtro de imigrantes com vários traits agora funcionam com especiação (0.10.0). Ressalva:
`mutation_var` continua recusado com `immigrant_selection` nesses casos.

### Environments, landscapes and dispersal through time (≈ 200)

**[P12]** Mantém P28 sem a restrição "do not yet work with speciation". Opcional (⚖ D3):
redes de rios (`river_network()`, `landscape_river()`, `env_river()`) e `env_seasonal()`, uma
frase com remissão ao artigo "Persistence in river networks under a flood pulse". É o ponto
de contato mais direto com a JBI.

### Approximate Bayesian Computation (≈ 450)

**[P13]** Mantém o núcleo de P29 (`abc_table()`, florestas para escolha de modelo
[@Pudlo_2016] e estimação [@Raynal_2019], `abc_recovery()`, `abc_cv()`, `abc_ppc()`).

**[P14, novo] Calibração e rodadas sequenciais.**
- `abc_calibrate()` (0.12.0): recalibra os intervalos pela transformada integral de
  probabilidade da verdade em simulações fora do ajuste [CITAR: Rodrigues et al. 2018; conferir
  no `data-raw/abc_recalibration.R` ou no help].
- `abc_sequential()` (0.12.0): ABC-SMC-RF [CITAR: Dinh et al. 2025; conferir no help de
  `abc_sequential()`].
- Resultados vão para Results (P27).

**[P15, novo] Estatísticas a partir de indivíduos.** `population_stats()`: variância dentro
das populações, divergência tipo QST, semivariâncias, `temporal_step` (deriva entre censos).
`sample_individuals()` amostra do motor de populações, ou dos indivíduos reais do IBM
(`source = "snapshot"`), com erro de medida e sessões (0.16.0). A frase de método é curta;
os números vão para Results.

### Validation, replication and comparison of engines (≈ 400)

**[P16] Três critérios de validação** (P30 atual), agora quatro: analítico; código contra
texto (P31); replicação com critérios fixados antes de rodar, registrados em commits;
comparação entre motores.

**[P17] Escolha dos modelos replicados.** Por que estes: mesmos níveis e escalas de tempo do
pacote (ver nesting map). ⚖ D2: incluir McPeek et al. (2024) e Livingston et al. (2017)?
- McPeek et al. 2024 [CITAR: Phil Trans R Soc B 379:20230126, doi 10.1098/rstb.2023.0126;
  conferir antes de pôr no `.bib`]: seleção de hábitat e evolução da dispersão em teias simples.
- Livingston et al. 2017 [CITAR: conferir no artigo `replication-livingston`]: microcosmos de
  protistas; replicação parcial.

**[P18] Recuperação de G** (P32 atual): mesmo desenho; acrescentar a reparametrização
G/(Ne/N) (`data-raw/abc_g_ne.R`).

**[P19] Orientação de G** (P33 atual): sem mudança.

### Application (≈ 150)

**[P20]** P34 atual (135 lagoas em Brie; @Jeliazkov_2014). Acrescentar o DOI do download do
GBIF para o pool regional (10.15468/dl.g4gz8u; `data-raw/anurans_pool/README.md`). ⚖ D5:
rerodar com a versão atual?

---

## Results (≈ 2000)

### Validation (≈ 250)

**[P21]** P35 atual (analítico). **Table 2** atualizada (conteúdo):

| Component | Reference | Result |
|:--|:--|:--|
| Drift of genetic means | @Lande_1976; @Lande_1979 | as now |
| Gene flow and selection | Migration–selection balance | as now |
| Ecological dynamics | mcomsimr; @Thompson_2020 | as now |
| Point speciation | @Ewens_1972 | as now |
| Protracted speciation | @Etienne_2012 | as now |
| Disturbance pulses | @Hajian_2026 | as now (0.998–0.999, 2,268 settings) |
| Engines compared | Population vs individual engine | Same outcome without evolution (KS p 0.34–0.57); Lande's response within 0.37%; equilibrium divergence 6% higher in individuals, explained by immigrants selected as a class |
| Evolving priority effects | @Urban_2009 | Population engine: two of five results; individual engine: five of seven |
| Regional neutrality | @Leibold_2019 | Population engine: neutrality and local dominance, faster regional drift; individual engine: all five criteria |
| Habitat selection, dispersal evolution | McPeek et al. 2024 (⚖ D2) | Model reproduced to 6e-14; Tables 1–2 of the article within the tolerances fixed in advance |
| Protist metacommunity | Livingston et al. 2017 (⚖ D2) | Partial: empirical analysis exact; simulated predator fraction too low |
| Recovery of G | ABC, 200 pseudo-observations | as now; G/(Ne/N) R² 0.92–0.96 |
| Orientation of **G** | ABC; @Cheverud_1988 | as now |

**[P22] Comparação dos motores** (novo; `data-raw/ibm_validation.R`,
`validation_individuals_mv.R`, `validation_individuals_loci.R`, `validation_two_class.R`):
- sem evolução, o IBM reproduz o motor de populações com loteria (três estatísticas dentro de
  2 EP; KS p 0,34–0,57);
- com 4000 microsites, a resposta à seleção segue Lande com a variância realizada (maior
  diferença 0,37% da mudança total);
- com vários traits, a divergência de equilíbrio entre dois sítios ficou cerca de 6% acima no
  IBM; a recursão de duas classes reproduziu o excesso em cerca de 1 ponto percentual, e o
  excesso some sem migração; daí `immigrant_selection = "two_class"`;
- erosão de G por deriva com 20, 100 e 500 loci dentro de 0,4% de (1 − 1/(2N))^(t+1); 20
  loci bastam;
- covariância realizada 2–6% acima da gênica: viés do estimador, 2N/(2N − 1), não do motor.
- Conferir os números nos `.rds` antes de citar (só os de `ibm_validation` foram conferidos
  nesta sessão, via a descrição do PR #201).

### Replications (≈ 900)

**[P23] Hajian-Forooshani & Chase (2026).** P53 atual, sem mudança.

**[P24] Urban & De Meester (2009).** Reestruturar em dois níveis.
- Motor de populações: dois resultados reproduzidos, três desvios (texto atual de P54).
- Motor individual (`data-raw/ibm_urban_study.R`; hipóteses fixadas antes no commit
  971a203d), 5 de 7 hipóteses:
  - H-U1: espécie que evolui contra uma que não evolui fica com 97% do sítio novo, mesmo
    chegando 50 passos depois;
  - H-U3: com variação existente, quem chega primeiro (10 passos) fica com 77,8%, 17,2 pontos
    acima do controle;
  - H-U2 falhou por pouco: com mutação, 74,7% (limiar 75%) e diferença de 14,1 (limiar 15);
  - H-U4: o efeito é maior com variação existente;
  - H-U5 e H-U6: as duas regiões da grade de dispersão (melhor dispersor ganha em taxas
    baixas, +0,39; perde por fluxo gênico em taxas altas, −0,33);
  - H-U7 falhou: a perda da fonte com dispersão alta não foi reproduzida (fontes misturadas
    em todas as taxas por volta do passo 2000; leitura post hoc: deriva ecológica).
  - Conferi os valores no `.rds`.
- Figura: `ibm_urban_delay.png` é a candidata para o painel b da Fig. 3.

**[P25] Leibold et al. (2019).** Reestruturar; é a mudança maior.
- Tradução corrigida: o Nm = 10 deles dá cerca de 0,5 imigrantes por mancha e geração, e a
  versão submetida usava 10 (PR #204). Dizer isso sem rodeio; é uma correção do texto
  submetido.
- Motor de populações na dispersão realizada (`data-raw/leibold_realised_dispersal.R`, 50
  réplicas, hipóteses no commit 85df781c): regional neutrality e local dominance (45,5–47,2%
  switched, 5,3–7,0% compartilhadas), mas as duas espécies persistem só em 18–38% das réplicas.
- Motor individual (`data-raw/ibm_leibold_study.R`, 30 réplicas, critérios no commit
  7304b77f), os cinco critérios passaram (conferido no `.rds`):
  - 6,0% compartilhadas e 44,0% switched;
  - R² do tipo de mancha 0,02 para composição e 0,94 para o valor reprodutivo médio;
  - 28 de 30 réplicas com as duas espécies; controle sem evolução com 97,6% pré-adaptadas.
- Varreduras: local dominance e persistência juntas só numa faixa intermediária de dispersão
  e extinção. Com Nm 1 e 3, perda de uma espécie em 26 e 18 de 30; com extinção 0,05, em
  todas; sem extinção, nenhuma mancha switched.
- Figura: `ibm_leibold_classes.png` ou `ibm_leibold_persistence.png` para o painel a da
  Fig. 3, no lugar do painel atual (G de 0 a 400 com o Nm errado). O painel atual mostra a
  neutralidade, que segue válida, mas com a dispersão traduzida errada.

**[P26] McPeek et al. (2024) e Livingston et al. (2017)** (⚖ D2; ≈ 150 palavras juntos, ou
fora):
- McPeek (`data-raw/validation_mcpeek2024.R`, `replication_mcpeek2024.R`): transcrição do
  modelo dos autores reproduzida a 6e-14 em 30 casos; com o desenho deles (16 manchas, 100
  réplicas de 50.000 gerações, 13 combinações), 84% das células da Table 1 deles dentro de
  0,1 com dispersão passiva e todas com seleção de hábitat; todas as razões da Table 2 deles
  dentro de 0,1 (maior diferença 0,016). Discordâncias: seis células sem seleção na dispersão
  passiva, uma categoria de distorção, um polimorfismo.
- Livingston: análise empírica exata; três testes preditivos (dinâmica sem distúrbio,
  renovação de meio e cistos, escala do experimento) sem reproduzir a fração única do
  predador; fechada como parcial (`data-raw/livingston_*.R`).

**[P27] Síntese das replicações** (P59 atual, que muda de sentido):
- Os dois modelos de populações foram reproduzidos sem mecanismos novos.
- Os dois IBMs foram reproduzidos pelo motor individual, com a demografia deles.
- O motor de populações reproduziu as assinaturas de neutralidade e de monopolização, mas não
  a persistência (Leibold), nem o efeito de ordem de chegada com mutação (Urban).
- Isso diz o que a aproximação quantitativa captura e o que não captura (ver Discussion P33).

### Recovery of parameters (≈ 500)

**[P28] G a partir de dados de comunidade.** P60 atual (R² 0,71/0,63 só com abundâncias;
0,95/0,93 com traços médios). Acrescentar:
- G/(Ne/N) R² 0,92–0,96 e resposta à seleção 0,89–0,94, contra 0,29–0,61 de Ne/N. Ressalva:
  nos casos com mutação, V_m/Ne teve R² 0,76–0,88 (`data-raw/abc_g_ne.R`, conferido).
- `population_stats()`: V_E recuperável (R² 0,72–0,96 contra 0,15–0,45); Ne/N de 0,08–0,33
  para 0,34–0,61; mais populações amostradas vale mais que mais indivíduos por população
  (`data-raw/abc_identifiability.R`).

**[P29] Orientação de G.** P61 atual, sem mudança.

**[P30, novo] Calibração e rodadas sequenciais.**
- `abc_calibrate()`: cobertura de 50–95% dentro de 2 EP em 15/20 casos (contra 2/20);
  intervalos conservadores até 30% mais estreitos; ressalva dos 87% com uma estatística e
  folhas pequenas (`data-raw/abc_recalibration.R`).
- `abc_sequential()`: intervalos de 90% 27% mais estreitos para dispersão e 19% para largura de
  nicho; não estreita parâmetros pouco informados; cobertura 0,85 com poucas simulações
  efetivas (aviso abaixo de 50) (`data-raw/abc_sequential.R`, `_diagnostics.R`).

### Illustration (≈ 250; ⚖ D3)

**[P31]** P62–P63 e Fig. 4 atuais (amplitudes, resgate). Manter só se couber; é o que
sustenta o parágrafo de biogeografia da Discussion (P34).

### Application (≈ 250)

**[P32]** P67 atual (anuros: neutro rejeitado; nicho fixo e evoluindo indistinguíveis).
Opcional: os dois testes posteriores (`seed_mean`, `data-raw/abc_colonisation.R`; filtro
conservado, `data-raw/abc_conserved_filter.R`): a competição continua escolhida.

---

## Discussion (≈ 1300)

**[P33] O que as replicações mostram** (P68–P69 atuais; muda de sentido).
- Hoje: os IBMs "departed", e a local dominance "could not be reproduced".
- Novo: com a demografia deles, os IBMs são reproduzidos; o motor de populações reproduz as
  assinaturas qualitativas, mas não a deriva regional nem a persistência.
- Lição: o resultado depende da demografia e da dispersão realizada, não só do regime de
  variância. A correção do Nm de Leibold é exemplo disso: uma tradução literal de um parâmetro
  mudou a conclusão.
- Interpretação (marcar como tal): a perda de espécies no motor de populações pode vir de
  populações menores com G constante alto (228–316 contra 360). Isso não foi testado.

**[P34, novo] Dois níveis de descrição no mesmo pacote.** O argumento central da v2, se a D1
for por aí:
- o mesmo cenário roda nos dois motores e é lido pelas mesmas funções;
- o motor de populações é rápido o bastante para ABC (P13); o IBM serve para checar se a
  aproximação basta naquele regime;
- regime em que a aproximação falhou: dispersão realizada baixa com recolonização por um
  fundador por vez.
- Custo do IBM: 0,0084 s por geração (clonal) e 0,0114 s (sexual) no protótipo de Leibold
  (`data-raw/ibm_prototype.R`). Conferir os tempos com `simulate_individuals()` na 0.16.0
  antes de citar.

**[P35] Consequência para biogeografia** (P70 atual). Mantém. Pode citar as redes de rios
(⚖ D3).

**[P36] Outras funções do pacote** (P71 atual). Encurtar para uma frase com remissão ao site.

**[P37] Limitações** (P72 atual, revisar item por item):
1. Fenótipo gaussiano e uma variância por população: vale só para o motor de populações; o
   IBM tem loci, reprodução sexuada e herança clonal. Ainda falta: ligação física entre loci,
   estrutura de estágios.
2. Tempo ecológico em paisagens estáticas: mantém (gen3sis, @Hagen_2021; BioGEEM,
   @Cabral_2019).
3. Dispersão no tempo com especiação: remover. Fica só a ressalva de `mutation_var` com
   `immigrant_selection`.
4. Identificabilidade: Ne isolado continua mal identificado, mas a intensidade da deriva
   (G/Ne) é recuperada; manter a recomendação de rodar a recuperação no desenho do estudo.
5. Réplicas: as replicações agora usam 30 a 100 réplicas, com critérios fixados antes; as
   ilustrações seguem sendo rodadas únicas.
6. Novo: o IBM não tem especiação (conferido: nem o código nem o help de
   `simulate_individuals()` a implementam; o help só remete a `speciation_control()`). A
   especiação fica no motor de populações.

**[P38] Síntese** (P73 atual). Atualizar para os dois motores.

---

## Statements e metadados

- `_data.qmd`: citar a 0.16.0 (DOI 10.5281/zenodo.24947836), ou a versão seguinte se algo do
  desenvolvimento (canalização) entrar no texto (⚖ D6).
- `_ai.qmd` (AIdIT): a declaração precisa refletir o uso real na v2. Se o texto em inglês for
  todo seu e a IA só tiver feito o mapa, o esqueleto e a conferência de números, diga isso. As
  simulações e os artigos do pacote foram feitos com o Claude Code; isso já está declarado e
  continua valendo.
- Title page: contagem de palavras a refazer.
- Figuras a refazer em `paper/figures.R`: Fig. 1 (dois motores), Fig. 3 (painéis do IBM para
  Leibold e Urban), nesting map (`vignettes/articles/nesting_map.png`, já atualizado no
  pacote).

---

## Resumo das decisões

| | Decisão | Recomendação |
|:--|:--|:--|
| D1 | Enquadramento e título com dois motores | Manter o foco quantitativo; o IBM entra como motor de referência que testa a aproximação |
| D2 | McPeek 2024 e Livingston 2017 na Table 2 | Incluir os dois em uma linha cada (McPeek é exato; omitir Livingston pareceria seletivo); custa ≈ 150 palavras e uma linha na Table 1 |
| D3 | Ilustração (Fig. 4) e redes de rios | Manter a Fig. 4 se couber; rios só em uma frase |
| D4 | Detalhe do IBM nos Métodos | Uma frase por grupo de opções; canalização e erro de medida fora |
| D5 | Rerodar a aplicação aos anuros | Sim, se os números puderem mudar com a identificação corrigida; senão, declarar a versão usada |
| D6 | Versão citada | 0.16.0, a menos que algo do desenvolvimento entre |

## Fora do texto (outro artigo)

Bloco I (`trophic_control()`, `adaptive_dynamics()`, `dormancy_control()`, Guariento 2026),
Bloco K (`trait_change()` como resultado, `wright()`, urbanização, gradientes de seleção,
PROCEED), piloto de NPE, canalização, `natal_site`, erro de medida, blocos espaciais em
`abc_cv()` (resultado negativo), trabalho para a rOpenSci.
