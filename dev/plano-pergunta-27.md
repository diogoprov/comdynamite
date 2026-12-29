# Plano: partição do resgate em metacomunidades (pergunta 27)

Rascunho de 2026-12-24. A pergunta vem de [`perguntas-em-aberto.md`](perguntas-em-aberto.md),
tema 11: numa paisagem fragmentada sob mudança direcional, quanto da persistência é resgate
evolutivo, quanto é resgate demográfico por imigração e quanto é troca de espécies, e como isso
muda com a conectividade e a topologia?

A proposta é um índice novo, a **partição contrafactual do resgate**. Ele divide a persistência
observada numa simulação entre quatro mecanismos e usa o valor de Shapley para repartir as
interações entre eles. O simulador conhece a verdade, então dá para medir cada mecanismo
desligando-o. Depois vem a pergunta empírica: com dados de levantamento, que é o que um ecólogo
tem, dá para recuperar essa partição?

---

## 1. O que já existe e o que seria novo

Conferido em 2026-12-24 com o OpenAlex (`resolve_references`, `search_works`) e com o Undermind
(`ask_references` no texto completo, exceto onde indicado).

- **Hufbauer et al. (2015)** separaram três resgates numa só espécie de *Tribolium*, com um
  fatorial 2 × 2:
  - imigrantes da mesma fonte, que aumentam o número sem mudar os genes (demográfico);
  - imigrantes de outra fonte que substituem residentes um a um, mudando os genes sem mudar o
    número (genético);
  - nenhum imigrante: adaptação a partir da variação existente (evolutivo).

  Os efeitos foram aditivos. O texto diz que "the relative strengths of demographic and
  genetic rescue … are untested". O fatorial estima efeitos de tratamento, mas não dá uma
  partição em porcentagens.
- **Durkee et al. (2024)**: imigrantes ingênuos atrasaram a adaptação em uma geração, mas não
  aumentaram a extinção. O desenho não isolou o efeito demográfico do genético dos imigrantes
  (li o texto completo do preprint de 2023).
- **Christie, Fitzpatrick & Searle (2026, TREE)**: dizem que os três tipos de resgate "are not
  mutually exclusive; for example, gene flow could lead to demographic, genetic, and
  evolutionary rescue". **Li só o resumo**; o texto completo não estava disponível. Antes de
  escrever o artigo é preciso ler e confirmar que eles não propõem uma partição quantitativa.
- **Uecker et al. (2026, preprint de revisão)**:
  - §7.1: "We first need to establish a no-evolution scenario for comparison … can be imposed
    by removing heritability."
  - §7.2: definem a probabilidade excedente de sobrevivência, P_excess = P(A) − P(B), com e
    sem evolução.
  - §6.1.2: "there is a need for rescue models with interacting species in spatial
    environments."
- **van Eldijk, Bisschop & Etienne (2020)** pedem para ver se o resgate demográfico "will
  counteract or aid evolutionary rescue". Também mostram que a curva de abundância final
  sozinha não identifica o resgate.
- **Pantel & Hermann (2026)**: a importância da evolução estimada com modelos conjuntos de
  distribuição de espécies cai quando a dispersão e a herdabilidade sobem.
- **Partições que já existem**, todas de mudança em traits ou em função, não de persistência:
  - Hairston et al. (2005) e Ellner, Geber & Hairston (2011): ecologia vs evolução na mudança
    de uma variável;
  - Govaert, Pantel & De Meester (2016): métricas de partição eco-evolutiva para população e
    comunidade;
  - Fox & Kerr (2012): equação de Price para ganho e perda de espécies;
  - Collins & Gardner (2009): equação de Price para mudança fisiológica, ecológica e
    evolutiva.

  A partição hierárquica (Chevan & Sutherland 1991), que é um valor de Shapley aplicado ao R²,
  já é familiar aos ecólogos.

**O que seria novo**, até onde as buscas mostram:

1. Partir a *persistência*, e não a mudança num trait.
2. Ter quatro componentes, incluindo a troca de espécies, que só existe com várias espécies.
3. Usar um contrafactual exato em vez de regressão.
4. Usar Shapley com precedência para lidar com a interação entre os mecanismos, o ponto que
   Christie et al. levantam.
5. Medir em três níveis de organização, com o mesmo cálculo.

Não achei trabalho que faça isso. A busca foi uma consulta OQL ("evolutionary/demographic/
community rescue" × "partition/decompos/Shapley/Price equation/counterfactual/attribut"; 88
resultados, li a amostra dos 25 mais relevantes) e uma busca semântica (os 20 primeiros de 50).
Isso não prova que não exista.

---

## 2. O índice

### 2.1 Os quatro mecanismos

O ponto de corte é o passo t₀, em que a mudança ambiental começa. As definições usam a
ocupação em t₀ para separar os fluxos de imigração sem ambiguidade.

| Jogador | Mecanismo | Desligado significa |
|---|---|---|
| **A**, adaptação local | Mudança genética dentro das populações: seleção, deriva e mutação | Médias genéticas congeladas a partir de t₀, **mantendo G na variância fenotípica** (ver 3.1) |
| **D**, resgate demográfico | Chegada de coespecíficos a sítios onde a espécie estava em t₀, inclusive recolonização depois de extinção local (o efeito resgate de Brown & Kodric-Brown 1977) | Esses imigrantes não chegam |
| **F**, resgate genético | O conteúdo genético dos imigrantes de D | Os imigrantes chegam com a média genética da população que os recebe, ou com a média dela em t₀ se ela tiver sumido: imigração "geneticamente neutra" |
| **T**, colonização de sítios novos | Chegada de uma espécie a sítios onde ela não estava em t₀. Para a própria espécie é o deslocamento da distribuição (a borda de avanço); para a comunidade do sítio é a troca de espécies | Essas chegadas não acontecem |

F só existe se D estiver ligado. É a mesma lógica do fatorial de Hufbauer et al. (2015),
agora dentro do simulador e para todas as espécies ao mesmo tempo.

Imigrante bloqueado **morre**: ele emigra e não chega. Assim a dinâmica da fonte é a mesma
em todos os cenários. Se ele ficasse em casa, desligar D aumentaria a população de origem, e o
contrafactual deixaria de mexer só no que se quer.

### 2.2 A partição

Seja v(S) o desfecho esperado (média sobre réplicas) quando só os mecanismos do conjunto S
estão ligados. São 12 conjuntos admissíveis, os subconjuntos de {A, D, F, T} em que F implica
D: 8 sem F e 4 com F e D. O efeito total do resgate é

  R = v({A, D, F, T}) − v(∅),

e v(∅) é a metacomunidade isolada e sem evolução depois de t₀. Para um desfecho binário, R é
a probabilidade excedente de persistência de Uecker et al. (2026), agora com todos os
mecanismos.

A contribuição de cada mecanismo é a média dos seus efeitos marginais (Shapley 1953) sobre as
ordens admissíveis. Os imigrantes e os seus genes formam uma união no sentido de Owen (1977),
em que D vem primeiro. As ordens são as 6 em que F vem logo depois de D:

  φⱼ = (1/6) Σ_{π admissível} [ v(Pⱼ^π ∪ {j}) − v(Pⱼ^π) ],

em que Pⱼ^π são os jogadores que vêm antes de j na ordem π. Por construção,
φ_A + φ_D + φ_F + φ_T = R.

*Correção da fase 0 (2026-12-25):* a primeira versão usava as 12 ordens em que D só vem antes
de F. Com elas, D chega cedo mais vezes que A e T e leva só ⅓ das suas interações com eles: num
jogo em que v = 1 só com D e T ligados, φ_D = ⅓ e φ_T = ⅔. Com a união, a interação fica meio a
meio, e um efeito que depende dos genes dos imigrantes (v = 1 só com D e F) vai todo para F. O
Shapley das 24 ordens, com v(S ∪ {F}) = v(S) quando D está desligado, também divide D × T meio a
meio, mas dá metade desse último efeito a D. A comparação está na vinheta "Partitioning
rescue".

Com dois jogadores dá para ver a lógica: φ_A = ½[(v(A) − v(∅)) + (v(AD) − v(D))]. É a média do
efeito da adaptação com e sem imigração, de modo que a interação é dividida meio a meio.

Além dos φ, o resultado traz:

- as **interações** do fatorial, sobretudo A × F (genes que chegam e alimentam a adaptação
  local) e A × T (adaptação que barra a chegada de espécies, a monopolização);
- as **frações**: sⱼ = φⱼ / Σ|φ|, porque os sinais podem ser opostos.

### 2.3 Três níveis de desfecho

O mesmo cálculo serve para três desfechos, medidos h passos depois de t₀:

1. **População**: fração das populações (sítio × espécie) presentes em t₀ que ainda existem.
2. **Espécie**: fração das espécies que persistem em algum sítio.
3. **Comunidade local**: riqueza média por sítio relativa a t₀. Pode ser trocada por um número
   de Hill ou pela abundância total.

O mesmo jogador T tem leituras diferentes em cada nível:

- **Nível 1 (população)**: colonizar sítios novos não conta, porque o desfecho só olha as
  populações que já existiam em t₀. O que sobra é a competição dos recém-chegados com os
  residentes, e por isso φ_T deve ser negativo.
- **Nível 2 (espécie)**: T inclui a própria espécie acompanhando o clima, o deslocamento da
  distribuição pela borda de avanço. φ_T pode ser positivo. Ele mede o resgate por
  acompanhamento do clima, separado do resgate por adaptação no lugar.
- **Nível 3 (comunidade)**: T é a troca de espécies, e φ_T deve ser positivo.

A distância entre os níveis 1 e 3 é uma medida de **compensação**: quanto da riqueza mantida
vem de espécies diferentes das originais.

*Correção de 2026-12-25:* a primeira versão deste plano dizia que φ_T seria negativo também no
nível 2 e que uma espécie só daria φ_T = 0. As duas coisas estavam erradas, porque T inclui o
deslocamento da distribuição da própria espécie.

### 2.4 Leituras esperadas dos sinais

- φ_A < 0 no nível 3 é a assinatura da monopolização: a adaptação de uns custa a persistência
  de outros, como em Thompson & Fronhofer (2019).
- φ_F < 0 é o afogamento gênico (*gene swamping*): imigrantes mal adaptados atrapalham a
  adaptação.
- A × F > 0 é o resgate genético no sentido de Hufbauer et al.: o fluxo gênico alimenta a
  adaptação.

---

## 3. O que falta no pacote

Conferido no código em 2026-12-24.

- **Já existe**:
  - `evolution_control(genetic_var = )` com um valor por espécie;
  - `dispersal_time` (emigração por passo e por espécie);
  - `pool` e `pool_from`, que abrem sítios ao longo do tempo mas não os fecham;
  - as paisagens `landscape_grid()`, `landscape_points()` e `landscape_river()`;
  - no objeto `mc_sim`, o histórico de colonização (`immigrants`, `migrant_load`), as médias
    genéticas registradas e `growth_history`;
  - `observe_detection()`, `sample_individuals()`, `summary_stats()` e `abc_fit()` para a
    fase 3.
- **Não existe** e precisa ser implementado:
  1. **Interruptores a partir de t₀**, por exemplo `counterfactual_control(step, adaptation,
     immigration, gene_flow, colonisation)`, aceito por `simulate_metacommunity()`:
     - **adaptação congelada.** Pôr G = 0 não serve como contrafactual. A documentação de
       `evolution_control()` diz que o crescimento paga o custo da variância fenotípica,
       √(|Ω| / |Ω + P|) com P = G + E. Zerar G muda esse custo e a adaptação ao mesmo tempo.
       O congelamento mantém P e zera a mudança das médias genéticas: seleção, deriva e
       mutação. É o "removing heritability" de Uecker et al. (§7.1), mas sem mexer na carga;
     - **máscara de chegada** por sítio × espécie, a partir da ocupação em t₀, separando D de
       T. Os imigrantes bloqueados morrem;
     - **imigração geneticamente neutra** (F desligado).
  2. **`rescue_partition()`**: recebe uma função de simulação, roda os 12 conjuntos × n
     réplicas com sementes pareadas e devolve φ, interações e frações nos três níveis, com
     intervalos por bootstrap sobre réplicas.
  3. **Mudança direcional**. `env_over_time()` gera um desvio autorregressivo estacionário,
     sem tendência. A tendência entra montando `env_time` à mão (tendência mais ruído), ou
     com uma opção nova, como `trend =`.
  4. **Estimadores observáveis**, para a fase 3. O pacote tem `trait_flex()` (Lepš) e
     `trait_partition()` (Peres-Neto), mas não as partições de Govaert et al. (2016) nem a de
     Fox & Kerr (2012). *Feito depois:* `trait_change()` (Govaert et al. 2016) e
     `function_change()` (Fox & Kerr 2012).

**Pareamento.** Com a mesma semente e os interruptores ligados só em t₀, as 12 corridas são
idênticas até t₀. Depois de t₀ elas se separam, porque cada mecanismo gasta números aleatórios
de um jeito diferente. O primeiro teste é que, com todos os interruptores ligados, a corrida
seja idêntica à corrida sem `counterfactual_control()`.

## 4. Dados empíricos e parametrização

Sugestão do mantenedor: os grupos de José Alexandre F. Diniz-Filho (UFG) e Fernanda P. Werneck
(INPA) têm trabalhos sobre resgate evolutivo que podem dar dados e parâmetros. Li o que deu
para ler em 2026-12-25. Os trechos vêm do texto completo, exceto onde indicado.

### 4.1 O que cada grupo mede, nos termos da partição

Os dois grupos medem coisas diferentes com o mesmo nome, "resgate evolutivo". A partição deixa
isso explícito.

- **Diniz-Filho e colaboradores: medem só A.**
  - Diniz-Filho et al. (2019) e Souza et al. (2023) comparam, população a população, a taxa
    de mudança do clima (em haldanes) com a taxa evolutiva máxima sustentável (MSER, de Bürger
    & Lynch), incluindo plasticidade.
  - Em Souza et al. (2023), as populações "will track local environmental changes
    independently", sem fluxo gênico nem imigração. A dispersão entra só na borda de avanço,
    como colonização de células vizinhas adequadas.
  - Nos termos deste plano: o resgate deles é A, e a borda de avanço é T no nível 2. Nem D nem
    F entram.
  - Diniz-Filho & Bini (2019) dizem que a dispersão a partir de populações vizinhas, num
    sistema de metapopulações, pode repor a variância genética, e que a fragmentação reduz o
    potencial de resgate porque "reduce[s] dispersal rates and create[s] strong population
    structure".
  - Na conclusão, eles dizem que a interação com outras ameaças "complicates achieving a final
    idea on the impacts at higher hierarchical or aggregated levels (e.g., biodiversity and
    ecosystem functions)". É o nível 3 da partição.
- **Azevedo, Faurby, Colli, Antonelli & Werneck (2024): medem D + F.**
  - Em *Kentropyx calcarata*, o "potencial de resgate evolutivo" é a área em que a
    distribuição prevista de um genótipo adaptado ao clima, em 2100, se sobrepõe à área que o
    outro genótipo perdeu.
  - O resgate acontece porque genótipos pré-adaptados chegam por dispersão através da floresta
    (simulada com o MigClim; o desmatamento é barreira). Isso é resgate por imigração e fluxo
    gênico, não adaptação no lugar.
  - Os próprios autores notam que "the latter case is often also called genetic rescue".
  - Resultado: com desmatamento moderado, a área com potencial de resgate é 76% a 191,6% maior
    que com desmatamento extremo, em 2070 e 2100.

**Consequência para a pergunta 27.** Pela partição, o desmatamento deveria reduzir φ_D + φ_F e
deixar A como único resgate possível nas manchas isoladas. Essa previsão sai diretamente da
comparação entre os dois grupos, e o simulador pode testá-la. É também um argumento para o
artigo: as duas linhas de trabalho chamam de "resgate evolutivo" componentes diferentes da
persistência.

### 4.2 O que dá para usar

| Fonte | O que oferece | Uso no plano | Situação |
|---|---|---|---|
| Souza et al. (2023), 7.193 espécies de anfíbios, grade de 1° | Faixas de parâmetros: h² de 0,2 a 0,4; λ de 1,1 a 1,25; ω² = 50σ²; σ² da variação de Bio8 na distribuição, corrigida por 1 − F_ST; tempo de geração do AmphiBio | Priors de `genetic_var`, crescimento máximo e largura de nicho para anfíbios; distribuições reais para montar um conjunto regional de espécies | Texto lido. O artigo indica o repositório github.com/Kelly-Souza/Evolutionary-rescue, que não conferi. A fórmula da MSERp não saiu na extração do texto, e a Tabela 1 dá T de 1,5 a 6 anos, em conflito com 0,25 a 12 no texto |
| Diniz-Filho & Bini (2019) | Exemplos com w de 100 a 120, h² de 0,3 a 0,4 e variância fenotípica de 2 a 2,5 | Casos de verdade conhecida da fase 0, de uma espécie e sem espaço | Lido em trechos (Consensus) |
| Azevedo et al. (2024), *K. calcarata*, 112 indivíduos | Tabela de SNPs e coordenadas no Dryad (doi:10.5061/dryad.wm37pvmtx, conferido); leituras brutas no SRA (PRJNA1111372); scripts em github.com/josue-azevedo/adaptation_genomics (não conferido); cobertura florestal a 1 km² para 2010, 2050 e 2100, cenários AB1 e A2 (Li et al. 2017, não conferido) | Estudo de caso com paisagem real: sítios com `landscape_points()`, conectividade cortada pelo desmatamento, dois genótipos como médias genéticas iniciais. Rodar a partição e comparar φ_D + φ_F com o mapa de "potencial de resgate" deles | Lido em trechos (Consensus) |
| Yves et al. (2025), lagarto amazônico; Pirani et al. (2026), *Dendropsophus elegans*, 29 indivíduos de 25 localidades e 3.447 SNPs | Sinais genômicos de adaptação local e *genomic offset* | Variação de partida entre populações, se os dados estiverem depositados | Só resumos lidos; o Consensus não tinha cópia aberta. Disponibilidade dos dados não conferida |
| Ribeiro, Freitas, Diniz-Filho & Campos (2026) | Deterioração em degraus vs gradual no resgate | Pode informar o fator "ritmo da mudança" da fase 2 | **Não lido**: o texto não estava acessível |

### 4.3 O que continua faltando

Nenhuma dessas fontes tem séries temporais de **comunidades** com dados genéticos ou de traits
ao longo do tempo. É disso que a fase 3 precisaria para testar os estimadores observáveis em
dados reais. Por enquanto, a fase 3 fica só com dados simulados. Os dados destes grupos servem
para parametrizar o simulador e para o estudo de caso de uma espécie, não para validar a
partição de comunidades.

---

## 5. Etapas

Os critérios de decisão são fixados antes de rodar, como nos estudos de `data-raw/abc_cv.R`.

### Fase 0: especificação e casos de verdade conhecida

*Feita em 2026-12-25:* vinheta `vignettes/articles/rescue-partition.Rmd` e testes em
`tests/testthat/test-counterfactual.R`. Os seis casos abaixo deram o esperado; três ajustes
(ordens de Owen, condições de φ_F = 0, φ_T com uma espécie) estão marcados nesta seção e na 2.2.

Escrever a definição formal (seção 2) como vinheta curta e verificar à mão os casos-limite:

- com dispersão nula, φ_D = φ_F = φ_T = 0;
- com G = 0 em todas as espécies, φ_A = 0;
- com todos os sítios ocupados por todas as espécies em t₀ (ou com um sítio só), φ_T = 0;
- com uma espécie só, φ_T no nível 2 é o resgate por deslocamento da distribuição, e no nível 1
  é zero, porque não há competidores chegando. *Na fase 0:* no nível 1, T sozinho não muda
  nada (v(T) = v(∅)), mas as populações novas mandam imigrantes de volta às células ocupadas
  em t₀, e φ_T leva metade da interação D × T;
- se o ambiente pré-mudança e a mudança forem iguais em todos os sítios, os imigrantes não
  carregam genes diferentes e φ_F ≈ 0. *Na fase 0:* φ_F = 0 exato só sem deriva, sem efeito
  fundador e sem perda e recolonização de populações. Com recolonização, os recolonizadores
  sem F levam a média que a população perdida tinha em t₀, enquanto as fontes continuaram se
  adaptando;
- num caso fonte-sumidouro com dois sítios e uma espécie, sem adaptação, a persistência no
  sumidouro vem toda de D. Isso bate com o Box 6 de Uecker et al., em que o resgate é a
  adaptação suficiente para persistir "were immigration cut off".

### Fase 1: implementação

- Os interruptores, `rescue_partition()` e a tendência em `env_time`.
- Testes do testthat:
  - igualdade exata com os interruptores todos ligados;
  - soma dos φ igual a R;
  - os casos-limite da fase 0;
  - médias genéticas constantes depois de t₀ com A desligado;
  - nenhuma chegada nas células bloqueadas.
- Um piloto para medir o tempo de uma corrida e dimensionar a fase 2. Não ponho números de
  custo antes do piloto.

*Piloto feito em 2026-12-25:* `data-raw/rescue_pilot.R`, resultados em
`data-raw/rescue_pilot.rds`, rodado neste contêiner com 4 núcleos e 20 réplicas.

Cenário: 25 sítios; o núcleo de dispersão é ajustado em cada topologia para que o número
efetivo de destinos de um emigrante, exp(entropia) da linha da matriz de dispersão, seja 4 em
média; gradiente de 0 a 100; ótimos espaçados; competição pela sobreposição de nichos;
sementes nos passos 1 a 10; mudança a partir do passo 101, medida 50 passos depois.

| Parte | Resultado |
|---|---|
| Tempo | 0,22 a 0,38 s por corrida, com pouca diferença entre 5, 15 e 30 espécies e entre as três topologias. Uma partição com 20 réplicas (240 corridas) levou cerca de 14 s com 4 núcleos. |
| Taxa como múltiplo k da taxa crítica | Não serve para o fatorial. A taxa crítica cresce com G, e k mexe na velocidade junto com a variância. Com G = 10, k = 2 e k = 4 não deixam o que particionar: v(ADFT) é 0,06 e 0. |
| Taxa fixa | Com 0,45 unidade por passo, os dois níveis de G dão resgate a particionar no nível da população: com G = 2, v(∅) = 0,40 e v(ADFT) = 0,64; com G = 10, 0,60 e 0,89. 0,3 e 0,6 também servem. |
| Réplicas | Para meia largura de 0,05 no intervalo de 95%: 16 réplicas para φ_A no nível da população, 15 no da comunidade e 37 no da espécie; os outros φ pedem 12 ou menos. Medido só no meio do desenho. |
| Riqueza realizada | Pools de 5, 15 e 30 espécies dão em t₀ cerca de 4, 8 e 13 espécies na metacomunidade, e 2,5, 4,6 e 6,0 por sítio. |
| Custo projetado | 360 células × 12 combinações × 37 réplicas ≈ 14 horas de CPU. São cerca de 3,5 horas em 4 núcleos; em 18 núcleos, perto de 1 hora, se escalar bem (não medido). |

Decisões para a fase 2:

- **Ritmo:** taxa absoluta fixa de 0,45 por passo para os dois níveis de G, e não um
  múltiplo da taxa crítica. A mudança abrupta é o mesmo deslocamento total aplicado em t₀.
- **Réplicas:** 40 por célula, acima das 37 do pior caso medido, porque os extremos do desenho
  (dispersão 0,001 ou 0,3) podem variar mais que o meio. Ainda dá cerca de 15 horas de CPU.
- **Riqueza:** o pool é o fator do desenho, e a riqueza realizada em t₀ entra na análise como
  covariável.
- O custo deixa de ser o risco que limita o desenho. Se preciso, dá para aumentar o número
  de sítios ou o horizonte.

### Fase 2: o experimento da pergunta 27

O fatorial, a ser ajustado pelo piloto:

- **topologia**: grade, pontos aleatórios e rede de rio, com o mesmo número de sítios e a
  mesma conectividade média;
- **dispersão**: cerca de 5 níveis em escala log;
- **variância genética**: dois níveis acima de zero, porque G = 0 já zera φ_A por
  construção;
- **ritmo da mudança**: gradual ou abrupta;
- **riqueza**: por exemplo 5, 15 e 30 espécies;
- **competição**: interespecífica mais fraca que a intraespecífica, ou igual.

As respostas são φ e as frações nos três níveis, mais as interações A × F e A × T. A análise
usa modelos mistos ou GAMs das frações em função dos fatores, com a réplica de paisagem como
efeito aleatório.

*Montada em 2026-12-25, com os critérios fixados antes de rodar:*

- **Scripts:** `data-raw/rescue_scenario.R` tem o cenário do piloto com a taxa fixa de 0,45;
  `data-raw/rescue_factorial.R` roda as 360 células com 40 réplicas e guarda cada célula ao
  terminar, para poder retomar; `data-raw/rescue_factorial_analysis.R` faz a análise.
- **Desenho:** todas as células usam a mesma semente. Assim, a réplica r de uma topologia tem a
  mesma paisagem em todas as células, e a paisagem entra como efeito aleatório cruzado com os
  outros fatores.
- **Resposta:** o φ de cada réplica. A partição é linear em v, então o φ da célula é a média
  dos φ das réplicas.
- **Modelo:** lme4, `phi ~ topologia + log10(dispersão) + G + mudança + log(pool) + competição +
  (1 | paisagem)`, com intervalos de Wald de 95%.
- **Médias por nível:** intervalos por 2000 reamostragens das paisagens.
- **H1** é sustentada se, no nível da população, a inclinação de log10(dispersão) for negativa
  para φ_A e positiva para φ_D, com os dois intervalos excluindo 0.
- **H2** é sustentada se, no nível da população, a média de φ_F for positiva com dispersão
  0,001 e negativa com 0,3, com os dois intervalos excluindo 0. O desenho não controla quanto
  as fontes estão adaptadas, então a dispersão faz esse papel: poucos imigrantes contra muitos.
- **H3** é sustentada se, no nível da comunidade, as inclinações de log10(dispersão) e de
  log(pool) forem positivas para φ_T, e se, no nível da população, a média de φ_T for negativa,
  com todos os intervalos excluindo 0. A fração de células com φ_A negativo na comunidade
  (monopolização) é só descrita.
- **Pergunta aberta:** o contraste rio − grade para φ_A e φ_D na população é reportado, sem
  hipótese.
- **Sensibilidade:** H3 refeita com log(espécies presentes em t₀) no lugar do pool.
- H4 fica fora deste fatorial; tem um bloco próprio, "Bloco da H4: perda de habitat", abaixo.

*Resultados, 2026-12-26.* As 360 células × 40 réplicas levaram 3,4 h de CPU somadas, em 4 núcleos.
Os arquivos são `data-raw/rescue_factorial.rds` (valores das 12 combinações por réplica) e
`data-raw/rescue_factorial_analysis.rds` (φ por réplica, coeficientes, médias e os testes).

φ médio por nível de dispersão (média sobre as outras condições; intervalos por reamostragem
das paisagens em `by_dispersal`):

| Nível | φ | 0,001 | 0,005 | 0,02 | 0,1 | 0,3 |
|---|---|---|---|---|---|---|
| população | A | 0,192 | 0,199 | 0,185 | 0,135 | 0,104 |
| população | D | 0,009 | 0,041 | 0,116 | 0,258 | 0,366 |
| população | F | 0,001 | −0,004 | −0,018 | −0,020 | −0,013 |
| população | T | −0,028 | −0,037 | −0,027 | −0,014 | −0,009 |
| espécie | A | 0,128 | 0,106 | 0,077 | 0,054 | 0,052 |
| espécie | D | 0,001 | −0,005 | −0,007 | −0,012 | −0,020 |
| espécie | F | 0,000 | 0,003 | 0,006 | 0,010 | 0,019 |
| espécie | T | −0,021 | −0,016 | −0,003 | 0,007 | 0,013 |
| comunidade | A | 0,204 | 0,210 | 0,192 | 0,142 | 0,111 |
| comunidade | D | 0,009 | 0,043 | 0,119 | 0,266 | 0,376 |
| comunidade | F | 0,001 | −0,004 | −0,019 | −0,025 | −0,020 |
| comunidade | T | 0,107 | 0,162 | 0,171 | 0,161 | 0,138 |

Veredito pelos critérios fixados antes:

- **H1, sustentada.** Inclinação de log10(dispersão) na população: φ_A −0,038 (IC −0,039 a
  −0,037); φ_D +0,147 (0,146 a 0,148). A troca de adaptação por demografia com a dispersão é a
  maior tendência do fatorial.
- **H2, sustentada.** φ_F na população: +0,0013 (0,0004 a 0,0021) com dispersão 0,001 e
  −0,013 (−0,016 a −0,011) com 0,3. O efeito positivo é pequeno; a carga de migração domina a
  partir de 0,005.
- **H3, sustentada.** Na comunidade, φ_T cresce com log10(dispersão) (+0,011; 0,009 a 0,012) e
  com log(pool) (+0,014; 0,013 a 0,015). Na população, φ_T médio é −0,023 (−0,024 a −0,022).
  A sensibilidade com log(espécies em t₀) dá +0,031 (0,028 a 0,033). Nenhuma célula teve φ_A
  negativo na comunidade, então não houve sinal de monopolização.
- **Ressalva para H3:** a média de φ_T na comunidade não é monotônica: sobe até 0,02 e cai
  depois (0,171 → 0,138). O modelo é linear em log10(dispersão), e a inclinação positiva
  resume uma curva em sino. Isso não muda o veredito, mas o texto deve mostrar a curva.
- **Pergunta aberta (rio − grade, população):** φ_A +0,012 (0,002 a 0,022), φ_D −0,055
  (−0,062 a −0,048). A rede de rio dá mais peso à adaptação e menos à demografia que a grade,
  com a mesma conectividade média.
- **Achado não previsto:** no nível da espécie, φ_D fica negativo e φ_F positivo com dispersão
  alta, ao contrário da população. Não examinei o mecanismo; fica como pergunta para olhar
  nas séries de uma célula antes de virar afirmação.

### Fase 3: dá para ver isso nos dados?

Em cada cenário, observar como um ecólogo observaria:

- ocupação com detecção imperfeita (`observe_detection()`);
- traits amostrados (`sample_individuals()`);
- poucas visitas e poucos anos.

Com esses dados, calcular os estimadores candidatos: as partições de Govaert et al. (2016) e
de Fox & Kerr (2012), e uma regressão ABC das frações sobre `summary_stats()` com `abc_fit()`.
Depois, medir quanto cada estimador recupera os φ verdadeiros. O limiar de "recupera" é
fixado antes de rodar.

É a ponte com Pantel & Hermann (2026) e com a pergunta 7: se a detecção cai com a dispersão,
isso deve aparecer aqui como perda de recuperação de φ_A quando φ_D cresce.

*Montada em 2026-12-26, com os critérios fixados antes de rodar o fatorial.* Os critérios foram
escritos no script de análise antes de um teste de fumaça com 20 células e 8 réplicas, que
serviu só para conferir o código e o tempo, e não foram mudados depois dele.

- **Scripts:** `data-raw/rescue_observed.R` refaz, com a mesma semente, o mundo real (os quatro
  mecanismos ligados) de cada réplica das 360 células da fase 2. É a corrida cujos desfechos a
  fase 2 registrou: conferi que o desfecho da população é idêntico. Ele observa esse mundo
  e guarda os estimadores. `data-raw/rescue_observed_analysis.R` compara com os φ verdadeiros.
- **Desenhos de observação**, todos do mesmo mundo:
  - `census`: abundâncias verdadeiras, 30 indivíduos medidos por população, 6 levantamentos
    (do passo 100, o início de t₀, ao 150, de 10 em 10);
  - `good`: detecção individual 0,5, disponibilidade 0,5 e 3 visitas; 10 indivíduos; 6
    levantamentos;
  - `short`: como `good`, mas só 2 levantamentos, no início e no fim;
  - `poor`: detecção 0,3, disponibilidade 0,3 e 2 visitas; 5 indivíduos; 2 levantamentos.
  Só se medem indivíduos das populações registradas. A disponibilidade entra porque, com
  detecção individual apenas, populações de dezenas de indivíduos quase nunca escapam.
- **Alvo:** o φ da célula, a média das 40 réplicas. O φ de uma réplica carrega também o ruído
  das suas corridas contrafactuais, que nenhum levantamento do mundo real enxerga.
- **Partições:** a correlação de Spearman, entre as 360 células, da média de um componente com o φ
  que ele deveria acompanhar. O intervalo de 95% vem de 2000 reamostragens das células. Os pares
  fixados são:
  - `within` de `trait_change()` com φ_A na população;
  - `sorting` com φ_D na população;
  - `turnover` com φ_T na comunidade;
  - `cde` de `function_change()` com φ_A + φ_D na população;
  - `sre_gain + sce_gain` com φ_T na comunidade.
  Um componente **recupera** se ρ ≥ 0,7 e o limite inferior for ≥ 0,5.
- **Regressão ABC:** `abc_fit()` prevê o φ da célula a partir das estatísticas de um único mundo
  observado. As estatísticas são os desfechos observados, os componentes das duas partições e
  `summary_stats()` no início e no fim. Os alvos são φ_A, φ_D e φ_F na população e φ_T na
  comunidade. As previsões são fora da amostra, em 5 dobras de células inteiras, com 300 árvores.
  R² = 1 − SQE/SQT sobre os mundos, com intervalo por reamostragem das células. **Recupera** se
  R² ≥ 0,5 e o limite inferior for ≥ 0,3.
- **H5** (a ponte com Pantel & Hermann 2026): no desenho `good`, o R² de φ_A na população é
  menor nas células com dispersão 0,1 e 0,3 do que nas células com 0,001 e 0,005. É sustentada se
  o intervalo da diferença (baixa − alta) excluir 0 e for positivo.
- **Descrito, sem critério:** a fração das populações verdadeiras que foi registrada, por
  desenho e por dispersão.
- Não há estimador observável previsto para φ_F. Ele entra só como alvo da regressão ABC.

#### Resultados da fase 3

*Rodada em 2026-12-26: 360 células × 40 réplicas × 4 desenhos, cerca de 30 min de levantamento
com 4 núcleos. Saídas em `data-raw/rescue_observed.rds` e
`data-raw/rescue_observed_analysis.rds`.*

**Partições** (ρ de Spearman entre células, com IC 95%):

| componente → alvo | census | good | short | poor |
|---|---|---|---|---|
| `within` → φ_A pop. | **0,90** (0,88–0,92) | **0,90** (0,87–0,92) | **0,90** (0,87–0,92) | **0,87** (0,84–0,89) |
| `sorting` → φ_D pop. | 0,64 (0,57–0,70) | 0,64 (0,57–0,70) | 0,64 (0,57–0,70) | 0,58 (0,51–0,65) |
| `turnover` → φ_T com. | 0,28 (0,18–0,38) | 0,55 (0,47–0,63) | 0,55 (0,46–0,64) | 0,66 (0,60–0,71) |
| `cde` → φ_A + φ_D pop. | 0,46 (0,39–0,52) | 0,47 (0,40–0,53) | 0,47 (0,40–0,53) | 0,47 (0,41–0,53) |
| ganhos → φ_T com. | 0,34 (0,25–0,43) | −0,01 (−0,11–0,09) | −0,01 (−0,11–0,09) | −0,26 (−0,35 a −0,16) |

Em negrito, o que passa no critério. Só o componente `within` de Govaert et al. (2016)
recupera, e recupera φ_A em todos os desenhos, inclusive o pior. `sorting` acompanha φ_D, mas
fica abaixo de 0,7. Nenhum componente de Fox & Kerr (2012) recupera.

**Regressão ABC** (R² fora da amostra, com IC 95%):

| alvo | census | good | short | poor |
|---|---|---|---|---|
| φ_A pop. | **0,91** (0,90–0,92) | **0,90** (0,89–0,92) | **0,90** (0,88–0,91) | **0,85** (0,83–0,87) |
| φ_D pop. | **0,90** (0,89–0,92) | **0,88** (0,86–0,90) | **0,88** (0,86–0,89) | **0,82** (0,80–0,84) |
| φ_F pop. | **0,57** (0,50–0,63) | **0,54** (0,46–0,60) | **0,53** (0,45–0,59) | 0,44 (0,37–0,51) |
| φ_T com. | **0,73** (0,69–0,76) | **0,68** (0,64–0,72) | **0,68** (0,64–0,72) | **0,57** (0,51–0,61) |

A regressão recupera os quatro alvos em `census`, `good` e `short`, e três em `poor`. φ_F
falha em `poor`: R² 0,44, abaixo de 0,5, embora o limite inferior, 0,37, passe de 0,3.

**H5: sustentada.** No desenho `good`, o R² de φ_A é 0,911 com dispersão baixa e 0,846 com
dispersão alta. A diferença é 0,065 (IC 0,032–0,100). O efeito é pequeno: φ_A continua bem
recuperado com dispersão alta.

**Fração registrada** das populações verdadeiras: 1 em `census`; de 0,87 a 0,83 em `good` e
`short`; de 0,50 a 0,45 em `poor`. Nos três desenhos com erro, ela cai um pouco com a
dispersão.

**Leitura e ressalvas:**

- Dois levantamentos rendem quase o mesmo que seis: `short` ≈ `good` em tudo. O que pesa é a
  qualidade da detecção e do tamanho da amostra (`poor`), não o número de anos.
- O R² da regressão ABC mede recuperação ao longo da amplitude do fatorial. As dobras deixam
  células inteiras de fora, mas os níveis dos fatores dessas células aparecem no treino. Parte
  do sucesso pode vir de a regressão reconhecer o cenário (dispersão, riqueza do pool) a partir
  das estatísticas, e não de ler o mecanismo dentro de um cenário. A fase 3 não separa essas
  duas coisas.
- O ρ de `turnover` com φ_T *sobe* quando a detecção piora (0,28 → 0,66). Já o ρ dos ganhos de
  Fox & Kerr *cai* e fica negativo em `poor`. Não examinei o mecanismo. Uma explicação possível,
  não testada, é que a perda de detecção cria colonizações e extinções aparentes que covariam
  com o cenário. Por isso, eu não usaria nenhum dos dois como estimador de φ_T.
- φ_T na comunidade tem forma de corcova com a dispersão (fase 2). Isso limita qualquer
  estimador monotônico avaliado por Spearman.

#### Ressalva da regressão ABC: cenário ou mecanismo?

*Critérios fixados em 2026-12-27, antes de rodar.* O script é
`data-raw/rescue_observed_robustness.R` e roda só o desenho `good`, com o mesmo modelo, as
mesmas estatísticas e as mesmas 300 árvores da fase 3.

- **Teste 1: deixar um nível de fora.** O alvo é o mesmo da fase 3: o φ da célula. Para cada
  um destes fatores, a regressão é treinada sem um nível e prevê as células desse nível:
  - dispersão: os níveis internos 0,005, 0,02 e 0,1 têm critério; os extremos 0,001 e 0,3 pedem
    extrapolação, que uma floresta aleatória não faz, e só são descritos;
  - tamanho do pool: o nível interno 15 tem critério; os extremos 5 e 30 só são descritos;
  - topologia: grade, pontos e rio, todos com critério.
  O R² é calculado sobre as previsões juntadas dos níveis de fora de cada fator. **Recupera**
  com o mesmo limiar da fase 3: R² ≥ 0,5 e limite inferior ≥ 0,3.
- **Teste 2: dentro da célula.** O alvo é o φ de cada réplica menos a média da célula. A
  pergunta é se a regressão ordena as réplicas de um mesmo cenário. São duas versões:
  - (a) um modelo treinado com o φ da réplica, em 5 dobras de células inteiras;
  - (b) as previsões da fase 3, treinadas com o φ da célula, sem novo ajuste.
  A medida é a correlação dentro das células, r_w, entre o φ e a previsão, ambos centrados na
  média da célula. O R² dentro das células também é reportado. O intervalo vem de 2000
  reamostragens das células. Há **sinal** se o limite inferior de r_w for > 0. **Recupera** se
  r_w ≥ 0,5 e o limite inferior for ≥ 0,3. Também é reportada a fração da variância do φ das
  réplicas que fica entre as células.
- **Limite do teste 2.** O φ de uma réplica inclui o ruído das suas corridas contrafactuais
  depois de t₀, que nenhum levantamento do mundo real vê. O teto de r_w é, portanto, menor que
  1, e não sei quanto menor. Medir esse teto exigiria repetir os contrafactuais com outras
  sementes depois de t₀.
- **Leitura combinada, fixada antes:**
  - se os dois testes passam, a regressão lê o mecanismo;
  - se só o teste 1 passa, ela reconhece cenários, inclusive cenários não vistos, mas não lê o
    mecanismo dentro de um cenário;
  - se nenhum passa, o R² da fase 3 é reconhecimento dos cenários do fatorial.

*Resultados, rodados em 2026-12-27 (0,9 h com 4 núcleos; saída em
`data-raw/rescue_observed_robustness.rds`).* Antes dessa rodada, um teste com 10 árvores
conferiu o código; os critérios acima já estavam escritos e não mudaram.

**Teste 1** (R² do φ da célula; em negrito, o que passa):

| alvo | dispersão, internos | pool, interno | topologia | dispersão, extremos | pool, extremos |
|---|---|---|---|---|---|
| φ_A pop. | **0,86** (0,83–0,88) | **0,89** (0,87–0,92) | **0,89** (0,87–0,91) | 0,82 | 0,79 |
| φ_D pop. | 0,30 (0,18–0,39) | **0,90** (0,86–0,92) | **0,84** (0,82–0,86) | 0,78 | 0,83 |
| φ_F pop. | 0,31 (0,16–0,42) | 0,37 (0,16–0,50) | **0,53** (0,45–0,60) | 0,05 | 0,41 |
| φ_T com. | **0,55** (0,47–0,62) | **0,67** (0,59–0,73) | 0,40 (0,31–0,47) | −1,11 | 0,62 |

**Teste 2** (r_w, correlação dentro das células; em negrito, o que recupera):

| alvo | fração entre células | (a) treinado na réplica | (b) previsões da fase 3 |
|---|---|---|---|
| φ_A pop. | 0,62 | **0,58** (0,57–0,60) | 0,24 (0,21–0,26) |
| φ_D pop. | 0,92 | 0,43 (0,40–0,45) | 0,29 (0,26–0,32) |
| φ_F pop. | 0,21 | 0,22 (0,20–0,24) | 0,00 (−0,02–0,03) |
| φ_T com. | 0,38 | **0,69** (0,68–0,70) | 0,25 (0,24–0,27) |

Há sinal dentro das células em todos os casos, menos φ_F na versão (b).

**Veredito por alvo:**

- **φ_A: a regressão lê o mecanismo.** Passa nos três fatores do teste 1 e recupera dentro das
  células (r_w 0,58). É o resultado mais robusto da fase 3 e concorda com o componente `within`
  de Govaert, que também recupera φ_A.
- **φ_T na comunidade: lê o mecanismo dentro de um cenário, mas não transfere entre
  topologias.** Recupera dentro das células (r_w 0,69) e generaliza para níveis de dispersão e
  pool não vistos. Falha ao prever uma topologia que ficou fora do treino (R² 0,40). Nas
  extremas da dispersão o R² é −1,1. Isso é o esperado para uma floresta que não extrapola uma
  resposta em corcova.
- **φ_D: em boa parte, reconhecimento de cenário.** 92% da variância de φ_D está entre as
  células, e o que a regressão acerta é principalmente essa parte. Ela falha ao interpolar
  níveis de dispersão não vistos (R² 0,30), embora a dispersão seja o fator que mais move φ_D.
  Dentro das células há sinal (r_w 0,43), mas abaixo do critério. O R² dentro das células é
  negativo: as previsões variam mais que o φ real entre as réplicas.
- **φ_F: não é recuperado.** Só passa na topologia. Dentro das células, o sinal é fraco (r_w
  0,22).
- **As previsões da fase 3 quase não ordenam réplicas** (r_w ≤ 0,29). Isso era esperado,
  porque elas foram treinadas com médias de células. Para ler o mecanismo réplica a réplica, o
  modelo tem de ser treinado no φ da réplica.

**Não explicado:** no teste 1, φ_D é previsto melhor quando saem as dispersões extremas (R²
0,78) do que quando saem as internas (0,30). Não examinei por quê.

**Consequência para a escrita:** a afirmação que se sustenta é que φ_A, e φ_T dentro de uma
mesma topologia, podem ser estimados de levantamentos comuns. Para φ_D, o que se estima é o
cenário de conectividade, não o mecanismo. φ_F fica fora do alcance dos levantamentos
simulados aqui.

#### Sensibilidade às definições

*Critérios fixados em 2026-12-27, antes de rodar.* É a mitigação do primeiro risco da seção 7.

- **Opções novas** de `counterfactual_control()`, que `rescue_partition()` repassa:
  - `without_adaptation = "no_variance"`: desligar a adaptação também tira G de P, e a carga
    da variância some. O padrão, `"freeze"`, congela as médias e mantém G em P.
  - `blocked = "stay"`: quem iria para uma célula fechada fica em casa. O padrão, `"die"`,
    faz o emigrante morrer no caminho.
- **Scripts:** `data-raw/rescue_sensitivity.R` roda cada alternativa, uma de cada vez, e
  `data-raw/rescue_sensitivity_analysis.R` compara as duas com a fase 2.
- **Células:** 90 das 360 da fase 2, com mudança gradual e inter 0,5. Elas cobrem todas as
  topologias, dispersões, G e pools. As 40 réplicas usam a mesma semente da fase 2; assim, os
  mundos reais e os contrafactuais que a alternativa não toca são os mesmos. Estimativa: 0,8 h
  por alternativa com 4 núcleos, tirada dos tempos da fase 2.
- **Teste 1, os vereditos.** H1, H2 e H3 são reavaliados com as regras da fase 2, nessas
  células, para cada definição, com o modelo
  φ ~ topologia + log10(dispersão) + G + log(pool) + (1 | paisagem). Mudança e inter são fixas
  nessas células. Uma alternativa é **robusta** para uma hipótese se o seu veredito for o
  mesmo da definição da fase 2 nas mesmas células.
- **Teste 2, a ordem das células.** Para cada mecanismo, na população e na comunidade, compara
  as médias de φ por célula de cada alternativa com as da fase 2. Calcula o ρ de Spearman entre
  as 90 células e a diferença média; os intervalos vêm de 2000 reamostragens das paisagens. A
  ordem é **estável** se ρ ≥ 0,8.
- **O que espero, escrito antes:**
  - `no_variance` só muda as combinações sem A. Sem a carga, o mundo sem adaptação persiste
    mais, então φ_A deve cair. Os outros φ mudam pela metade das interações com A que a
    partição atribui a cada um.
  - `stay` só muda as combinações sem D ou sem T. As fontes deixam de perder emigrantes, então
    o mundo contrafactual persiste mais, e φ_D e φ_T devem encolher em módulo.
  - Não tenho base para prever se algum veredito muda.

#### Resultados da sensibilidade

A rodada completa terminou em 2026-12-27, com as 90 células nas duas alternativas e 40
réplicas cada. Antes dela, rodei um teste de fumaça com 3 células e 3 réplicas, fora do
repositório, só para conferir o pareamento. Nele, as combinações que a alternativa não toca
saíram idênticas às da fase 2: todas as com A sob `no_variance` (270 de 270) e todas as com D e
T sob `stay` (180 de 180). Saídas: `data-raw/rescue_sensitivity.rds` e
`data-raw/rescue_sensitivity_analysis.rds`.

**φ médio nas 90 células:**

| definição | nível | φ_A | φ_D | φ_F | φ_T |
|---|---|---|---|---|---|
| fase 2 | população | 0,186 | 0,158 | −0,018 | −0,009 |
| `no_variance` | população | 0,192 | 0,158 | −0,017 | −0,009 |
| `stay` | população | 0,186 | 0,142 | −0,018 | −0,010 |
| fase 2 | comunidade | 0,196 | 0,167 | −0,023 | 0,133 |
| `no_variance` | comunidade | 0,202 | 0,168 | −0,022 | 0,133 |
| `stay` | comunidade | 0,195 | 0,154 | −0,023 | 0,129 |

**Teste 1, os vereditos: robustos.** Nas 90 células, os vereditos da definição da fase 2 são H1
apoiada, H2 não apoiada e H3 apoiada. As duas alternativas dão os mesmos três vereditos. As
estimativas, com intervalo de 95%, são estas:

| estatística | fase 2 | `no_variance` | `stay` |
|---|---|---|---|
| H1: A ~ log10 dispersão | −0,042 [−0,045; −0,039] | −0,045 [−0,047; −0,042] | −0,041 [−0,044; −0,039] |
| H1: D ~ log10 dispersão | 0,158 [0,156; 0,161] | 0,158 [0,156; 0,161] | 0,138 [0,135; 0,140] |
| H2: F médio, dispersão 0,001 | −0,002 [−0,004; −0,001] | −0,003 [−0,004; −0,001] | −0,002 [−0,004; −0,001] |
| H2: F médio, dispersão 0,3 | −0,018 [−0,020; −0,015] | −0,017 [−0,020; −0,014] | −0,018 [−0,020; −0,015] |
| H3: T comunidade ~ log10 dispersão | 0,0067 [0,0045; 0,0088] | 0,0061 [0,0039; 0,0082] | 0,0042 [0,0021; 0,0063] |
| H3: T comunidade ~ log pool | 0,0087 [0,0062; 0,0113] | 0,0091 [0,0065; 0,0116] | 0,0060 [0,0034; 0,0085] |
| H3: T médio na população | −0,0091 [−0,0099; −0,0083] | −0,0092 [−0,0100; −0,0084] | −0,0102 [−0,0109; −0,0095] |

H2 falha nas três definições pelo mesmo motivo: φ_F é negativo também com dispersão baixa,
então não muda de sinal.

**Teste 2, a ordem das células: estável.** Nas 16 comparações (2 alternativas × 4 mecanismos ×
2 níveis), ρ fica entre 0,876 e 0,997. O menor valor é φ_T na população sob `stay`, com
ρ = 0,876 [0,746; 0,859]. Nesse caso, o limite inferior fica abaixo de 0,8.

Em várias linhas, o ρ calculado nos dados fica acima do intervalo bootstrap; um exemplo é φ_F na
população sob `no_variance`, com 0,975 [0,936; 0,969]. Minha leitura, que não testei, é esta:
reamostrar paisagens com reposição repete algumas delas. Assim, as médias por célula ficam mais
ruidosas, e o ρ cai. Se for isso, o intervalo é conservador.

As diferenças médias entre as alternativas e a fase 2 são:
- φ_A: +0,006 sob `no_variance`, nos dois níveis;
- φ_D: −0,016 na população e −0,013 na comunidade, sob `stay`;
- φ_T: −0,001 na população e −0,004 na comunidade, sob `stay`.

Nos outros casos, o intervalo da diferença inclui zero.

**Contra as expectativas escritas antes:**
- **`no_variance` baixa φ_A: errei o sinal.** φ_A subiu cerca de 0,006, e a inclinação de A com
  a dispersão ficou um pouco mais negativa. Uma leitura possível, tirada da fórmula de
  `evolution_growth()` e não testada, é que o termo de variância tem dois efeitos.
  - Um custo: a variância encolhe r_max pelo fator √(σ²/(σ² + v)).
  - Um amortecimento: a variância alarga o denominador da penalidade do atraso,
    exp(−(e − p)²/(2(σ² + v))).
  - Com as médias congeladas sob mudança, o atraso cresce, e o amortecimento passa a pesar mais
    que o custo. Tirar G deixa então o mundo sem adaptação pior, e φ_A sobe.
- **`stay` encolhe φ_D: confirmado.** A inclinação de D com a dispersão caiu de 0,158 para 0,138
  sem mudar o veredito de H1.
- **`stay` encolhe φ_T: em parte.** Na comunidade, φ_T caiu pouco, e as inclinações de H3
  caíram cerca de um terço. Na população, φ_T ficou um pouco mais negativo, ao contrário do
  esperado.
- **Vereditos.** Nenhum mudou.

**Conclusão.** Nas células testadas, as conclusões da fase 2 sobre H1, H2 e H3 não dependem
destas duas escolhas de definição. As escolhas mudam as magnitudes em até 0,016, e mais em φ_D
sob `stay`. O teste não cobre mudança abrupta nem inter 1.

#### Bloco da H4: perda de habitat

*Critérios fixados em 2026-12-28, antes da rodada completa.*

- **Cenário** (`data-raw/rescue_habitat_scenario.R`): é o da fase 2, com uma fração dos 25
  sítios perdida de vez no passo 61, 40 passos antes do início da mudança (t₀ = 101).
  - Os emigrantes que vão para um sítio perdido morrem no caminho, e as populações ali
    acabam.
  - Em t₀ esses sítios já estão vazios. Como os desfechos são relativos às células ocupadas em
    t₀, eles medem o resgate no habitat que sobra.
  - Os sítios perdidos saem de uma ordem aleatória sorteada uma vez por réplica. Assim, os
    perdidos com 20% estão entre os perdidos com 40%.
  - A ordem vem de um gerador separado, e o estado do gerador da sessão é restaurado. Por
    isso, as células com perda 0 são as células da fase 2 com os mesmos fatores.
- **Desenho** (`data-raw/rescue_habitat.R`): 120 células, com 40 réplicas e a semente da
  fase 2.
  - Fatores: topologia × dispersão (5 níveis) × G (2, 10) × perda (0; 0,2; 0,4; 0,6).
  - Fixos: mudança gradual, pool de 15 espécies e inter 0,5.
  - Estimativa: até 1,2 h com 4 núcleos, tirada dos tempos das mesmas células na fase 2. Com
    menos habitat, a rodada deve ser mais curta.
- **Análise** (`data-raw/rescue_habitat_analysis.R`): φ por réplica, no nível da população,
  com o modelo φ ~ topologia + log10(dispersão) + G + perda + (1 | paisagem) e intervalos de
  Wald de 95%.
  - **H4a:** a inclinação da perda é negativa para φ_D + φ_F e também para
    (φ_D + φ_F) − φ_A, com os dois intervalos excluindo 0. Isto é, a perda reduz a
    contribuição da imigração e do fluxo gênico, e a reduz mais do que a da adaptação.
  - **H4b:** o resgate que sobra é adaptação no lugar. A fração da adaptação,
    φ_A / (φ_A + φ_D + φ_F) calculada das médias das células, é maior com perda 0,6 que com
    perda 0. O intervalo da diferença vem de 2000 reamostragens das paisagens, as mesmas em
    todas as perdas, e precisa excluir 0.
  - **H4 é sustentada** se H4a e H4b forem.
- **Descrito, sem critério:**
  - os mesmos modelos no nível da comunidade;
  - φ por perda e por dispersão;
  - a interação perda × log10(dispersão) para φ_A e φ_D + φ_F;
  - o resgate total, v(ADFT) − v(∅), por perda;
  - a conectividade do habitat que sobra, isto é, a fração dos emigrantes de um sítio
    restante que cai em habitat;
  - a conferência de que as células com perda 0 dão os mesmos valores da fase 2.
- **Limite do desenho:** G é fixo. O caminho de Diniz-Filho & Bini (2019), em que a
  fragmentação reduz o resgate por perda de variância, não entra aqui. O teste é, portanto,
  conservador para φ_A: nada no modelo faz a adaptação cair com a fragmentação, a não ser as
  populações menores.
- **Teste de fumaça feito antes de fixar os critérios,** relatado aqui por transparência:
  16 células (grade e pontos; dispersão 0,001 e 0,3; G 2 e 10; as quatro perdas) com 3
  réplicas.
  - Nele, H4a e H4b saíram sustentadas. A fração da adaptação passou de 0,50 com perda 0 para
    0,65 com perda 0,6.
  - As células com perda 0 deram os mesmos valores da fase 2 (720 de 720).
  - Os critérios acima são os que eu tinha escrito na análise antes de ver esse resultado. Não
    os mudei depois dele, mas o leitor deve saber que eu vi a tendência antes da rodada
    completa.

#### Resultados da H4

A rodada completa terminou em 2026-12-28: 120 células × 40 réplicas, em 0,64 h com 4 núcleos.
As células com perda 0 deram os mesmos valores da fase 2, 72 000 de 72 000. Saídas:
`data-raw/rescue_habitat.rds` e `data-raw/rescue_habitat_analysis.rds`.

**A perda corta a conectividade.** A fração dos emigrantes de um sítio restante que cai em
habitat é de 1 sem perda, cerca de 0,79 com 20%, 0,57 com 40% e 0,35 a 0,38 com 60%. Os valores
são parecidos nas três topologias.

**φ médio por perda, população:**

| perda | φ_A | φ_D | φ_F | φ_T | φ_D + φ_F | v(ADFT) − v(∅) | v(ADFT) |
|---|---|---|---|---|---|---|---|
| 0 | 0,182 | 0,161 | −0,018 | −0,009 | 0,143 | 0,316 | 0,803 |
| 0,2 | 0,189 | 0,139 | −0,016 | −0,011 | 0,123 | 0,301 | 0,804 |
| 0,4 | 0,196 | 0,113 | −0,011 | −0,009 | 0,102 | 0,290 | 0,815 |
| 0,6 | 0,202 | 0,082 | −0,009 | −0,008 | 0,074 | 0,268 | 0,821 |

**Inclinação da perda na população**, com o modelo pré-registrado (de 0 a 1 de perda):

| resposta | estimativa | IC 95% |
|---|---|---|
| φ_A | +0,033 | 0,026 a 0,041 |
| φ_D | −0,131 | −0,139 a −0,123 |
| φ_F | +0,016 | 0,013 a 0,020 |
| φ_T | +0,003 | −0,000 a 0,006 |
| φ_D + φ_F | −0,115 | −0,123 a −0,106 |
| (φ_D + φ_F) − φ_A | −0,148 | −0,161 a −0,135 |
| v(ADFT) − v(∅) | −0,078 | −0,089 a −0,068 |

**Veredito pelos critérios fixados antes:**
- **H4a, sustentada.** φ_D + φ_F cai com a perda, e (φ_D + φ_F) − φ_A também, com os dois
  intervalos abaixo de 0.
- **H4b, sustentada.** A fração da adaptação, φ_A / (φ_A + φ_D + φ_F), passou de 0,56 sem perda
  para 0,73 com 60% de perda. A diferença é 0,173 (0,159 a 0,186).
- **H4, sustentada.**

**O que o critério não previa:**
- **φ_A sobe com a perda, em vez de só cair menos.** O aumento vem da dispersão alta: a
  interação perda × log10(dispersão) é positiva para φ_A (+0,046; 0,038 a 0,055). Com
  dispersão 0,3, φ_A vai de 0,117 sem perda a 0,177 com 60%; com dispersão 0,001, fica perto
  de 0,21 a 0,22 em todas as perdas.
- **φ_F fica menos negativo,** de −0,018 para −0,009. Uma leitura possível, não testada, é que
  a perda reduz a carga de migração. Com menos imigrantes de fontes mal adaptadas, a
  adaptação local pesa mais e a carga do fluxo gênico pesa menos.
- **φ_D cai mais com a dispersão alta:** a interação perda × log10(dispersão) é −0,116 para
  φ_D + φ_F (−0,125 a −0,106). Com dispersão 0,001, quase não há resgate por imigração para
  perder.
- **O resgate total cai, mas v(ADFT) não.** Na população, v(ADFT) sobe um pouco, de 0,803 para
  0,821, enquanto v(ADFT) − v(∅) cai de 0,316 para 0,268. Então v(∅) sobe com a perda.
  - Minha leitura, também não testada: as populações que sobram em t₀ no habitat restante já
    passaram por 40 passos de filtro depois da perda, e as que persistiam mal já tinham
    sumido.
  - Por isso, esta comparação entre perdas é condicional às células ocupadas em t₀, e não um
    efeito da perda sobre todo o habitat original.
- **Comunidade:** as inclinações vão no mesmo sentido (φ_A +0,026; φ_D + φ_F −0,119). φ_T cai
  bastante (−0,106; −0,113 a −0,099): com menos sítios e menos conectados, há menos
  colonização. O resgate total cai mais na comunidade (−0,199) que na população.

**Conclusão.** No modelo com G fixo, a perda de habitat antes da mudança desloca o resgate da
imigração para a adaptação no lugar, como a H4 previa. A troca é mais forte com dispersão alta.
Fica sem teste o outro lado da comparação da H4, a perda de variância com a fragmentação
(Diniz-Filho & Bini 2019), que poderia reduzir φ_A. Um bloco com variância dinâmica
(`mutation_var` e deriva) o testaria.

### Fase 4: escrita

Dois produtos possíveis, a decidir depois da fase 2:

1. um artigo de métodos com o índice e a função;
2. um artigo de teoria com o resultado da pergunta 27.

As revistas mais frequentes no tema 11 foram Proc. R. Soc. B, PNAS e Oikos.

---

## 6. Hipóteses

São expectativas tiradas da literatura citada, a serem testadas, não resultados.

- **H1.** φ_A cai e φ_D sobe com a conectividade. É a troca entre adaptação local e triagem de
  espécies de Urban et al. (2011) e o padrão de detecção de Pantel & Hermann (2026).
- **H2.** φ_F muda de sinal: é positivo quando as fontes já estão pré-adaptadas e negativo,
  por afogamento gênico, com dispersão alta a partir de fontes mal adaptadas (Durkee et al.
  2024; Thompson & Fronhofer 2019).
- **H3.** No nível da comunidade, φ_T cresce com a riqueza e a conectividade, e φ_A pode ser
  negativo por monopolização (Thompson & Fronhofer 2019). No nível da população, φ_T é
  negativo.
- **H4.** A perda de habitat que corta a conectividade reduz φ_D + φ_F mais do que φ_A, e o
  resgate que sobra nas manchas isoladas é adaptação no lugar. Vem da comparação entre
  Azevedo et al. (2024), que medem resgate por dispersão de genótipos e acham que o
  desmatamento o limita, e Diniz-Filho & Bini (2019), que esperam menos resgate com
  fragmentação por perda de variância.
- **Pergunta aberta, sem hipótese.** Não achei base na literatura lida para prever se a rede
  de rio difere da grade com a mesma conectividade média.

---

## 7. Riscos

- **A partição depende das definições.** Ela muda com a linha de base, v(∅), e com o que
  "desligar" quer dizer: congelar ou zerar G; imigrante bloqueado que morre ou que fica em
  casa. Mitigação: reportar a sensibilidade às duas alternativas de cada escolha.
- **Interações grandes.** Quando A × F ou A × T forem grandes, as frações sⱼ perdem
  interpretação isolada. Por isso as interações entram sempre no resultado.
- **Pareamento fraco depois de t₀** aumenta a variância. Mitigação: mais réplicas ou fluxos
  de números aleatórios separados por processo, se o piloto mostrar que é preciso.
- **Concorrência.** Christie et al. (2026) podem ter uma proposta quantitativa que eu não vi,
  porque li só o resumo. O passo 1 da fase 4 é ler o texto completo.
- **Custo.** 12 conjuntos × réplicas × células do fatorial. *Medido no piloto:* cerca de 15 horas
  de CPU para 360 células com 40 réplicas.

---

## Referências

DOIs conferidos com `resolve_references` do OpenAlex em 2026-12-24 e, os da seção 4, em 2026-12-25, todos com correspondência
exata.

- Azevedo, J. A. R., Faurby, S., Colli, G. R., Antonelli, A. & Werneck, F. P. 2024.
  Deforestation limits evolutionary rescue under climate change in Amazonian lizards. Divers.
  Distrib. doi:10.1111/ddi.13860 (dados: doi:10.5061/dryad.wm37pvmtx; texto lido em trechos)
- Brown, J. H. & Kodric-Brown, A. 1977. Turnover rates in insular biogeography: effect of
  immigration on extinction. Ecology. doi:10.2307/1935620
- Chevan, A. & Sutherland, M. 1991. Hierarchical partitioning. Am. Stat.
  doi:10.1080/00031305.1991.10475776
- Christie, M. R., Fitzpatrick, S. W. & Searle, C. L. 2026. Which rescue to the rescue?
  Disentangling demographic, evolutionary, and genetic rescue. Trends Ecol. Evol.
  doi:10.1016/j.tree.2026.08.010 (só o resumo foi lido)
- Collins, S. & Gardner, A. 2009. Integrating physiological, ecological and evolutionary
  change: a Price equation approach. Ecol. Lett. doi:10.1111/j.1461-0248.2009.01340.x
- Diniz-Filho, J. A. F. et al. 2019. A macroecological approach to evolutionary rescue and
  adaptation to climate change. Ecography. doi:10.1111/ecog.04264 (só o resumo foi lido)
- Diniz-Filho, J. A. F. & Bini, L. M. 2019. Will life find a way out? Evolutionary rescue and
  Darwinian adaptation to climate change. Perspect. Ecol. Conserv.
  doi:10.1016/j.pecon.2019.06.001 (texto lido em trechos)
- Durkee, L. F., Olazcuaga, L., Melbourne, B. A. & Hufbauer, R. A. 2024. Immigration delays
  but does not prevent adaptation following environmental change: experimental evidence.
  J. Evol. Biol. doi:10.1093/jeb/voae031 (texto lido no preprint, doi:10.1101/2023.08.31.555763)
- Ellner, S. P., Geber, M. A. & Hairston, N. G. 2011. Does rapid evolution matter? Measuring
  the rate of contemporary evolution and its impacts on ecological dynamics. Ecol. Lett.
  doi:10.1111/j.1461-0248.2011.01616.x
- Fox, J. W. & Kerr, B. 2012. Analyzing the effects of species gain and loss on ecosystem
  function using the extended Price equation partition. Oikos.
  doi:10.1111/j.1600-0706.2011.19656.x (OpenAlex: 2011)
- Govaert, L., Pantel, J. H. & De Meester, L. 2016. Eco-evolutionary partitioning metrics:
  assessing the importance of ecological and evolutionary contributions to population and
  community change. Ecol. Lett. doi:10.1111/ele.12632
- Hairston, N. G., Ellner, S. P., Geber, M. A., Yoshida, T. & Fox, J. A. 2005. Rapid evolution
  and the convergence of ecological and evolutionary time. Ecol. Lett.
  doi:10.1111/j.1461-0248.2005.00812.x
- Hufbauer, R. A. et al. 2015. Three types of rescue can avert extinction in a changing
  environment. PNAS. doi:10.1073/pnas.1504732112
- Owen, G. 1977. Values of games with a priori unions. Em: Mathematical Economics and Game
  Theory: Essays in Honor of Oskar Morgenstern, pp. 76–88. Springer.
  doi:10.1007/978-3-642-45494-3_7
- Pantel, J. H. & Hermann, R. J. 2026. Detection of eco-evolutionary dynamics in communities
  using joint species distribution models. Ecol. Lett. doi:10.1111/ele.70270
- Pirani, R. M. et al. 2026. Integrating genomic tools to predict climate adaptation and
  vulnerability across a latitudinal gradient in a Brazilian Atlantic Forest treefrog.
  Heredity. doi:10.1038/s41437-026-00912-y (só o resumo foi lido)
- Ribeiro, R. A. S., Freitas, O., Diniz-Filho, J. A. F. & Campos, P. R. A. 2026. Stepwise versus
  gradual deterioration: consequences for evolutionary rescue. Ecol. Model.
  doi:10.1016/j.ecolmodel.2026.111681 (não lido)
- Shapley, L. S. 1953. A value for n-person games. Em: Contributions to the Theory of Games II.
  Princeton University Press. doi:10.1515/9781400881970-018 (DOI da reedição digital)
- Souza, K. S. et al. 2023. Evolutionary rescue and geographic range shifts under climate change
  for global amphibians. Front. Ecol. Evol. doi:10.3389/fevo.2023.1038018
- Thompson, P. L. & Fronhofer, E. A. 2019. The conflict between adaptation and dispersal for
  maintaining biodiversity in changing environments. PNAS. doi:10.1073/pnas.1911796116
- Uecker, H. et al. 2026. Modeling evolutionary rescue. EcoEvoRxiv (preprint).
  doi:10.32942/x25d4t
- Urban, M. C., De Meester, L., Vellend, M., Stoks, R. & Vanoverbeke, J. 2011. A crucial step
  toward realism: responses to climate change from an evolving metacommunity perspective.
  Evol. Appl. doi:10.1111/j.1752-4571.2011.00208.x
- van Eldijk, T. J. B., Bisschop, K. & Etienne, R. S. 2020. Uniting community ecology and
  evolutionary rescue theory: community-wide rescue leads to a rapid loss of rare species.
  Front. Ecol. Evol. doi:10.3389/fevo.2020.552268
- Yves, A., Azevedo, J. A. R., Pirani, R. M. & Werneck, F. P. 2025. Local adaptation has a role
  in reducing vulnerability to climate change in a widespread Amazonian forest lizard.
  Heredity. doi:10.1038/s41437-025-00765-x (só o resumo foi lido)
