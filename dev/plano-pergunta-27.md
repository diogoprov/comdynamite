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
| **T**, troca de espécies | Chegada de espécies a sítios onde não estavam em t₀ | Essas chegadas não acontecem |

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

A contribuição de cada mecanismo é o valor de Shapley (Shapley 1953) restrito às ordens
admissíveis, as 12 permutações em que D vem antes de F:

  φⱼ = (1/12) Σ_{π admissível} [ v(Pⱼ^π ∪ {j}) − v(Pⱼ^π) ],

em que Pⱼ^π são os jogadores que vêm antes de j na ordem π. Por construção,
φ_A + φ_D + φ_F + φ_T = R.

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

A troca de espécies não salva uma espécie, só uma propriedade da comunidade. Por isso φ_T deve
ser negativo nos níveis 1 e 2, porque recém-chegados competem com residentes, e positivo no
nível 3. A distância entre os níveis é uma medida de **compensação**: quanto da riqueza
mantida vem de espécies diferentes das originais.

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
     Fox & Kerr (2012).

**Pareamento.** Com a mesma semente e os interruptores ligados só em t₀, as 12 corridas são
idênticas até t₀. Depois de t₀ elas se separam, porque cada mecanismo gasta números aleatórios
de um jeito diferente. O primeiro teste é que, com todos os interruptores ligados, a corrida
seja idêntica à corrida sem `counterfactual_control()`.

---

## 4. Etapas

Os critérios de decisão são fixados antes de rodar, como nos estudos de `data-raw/abc_cv.R`.

### Fase 0: especificação e casos de verdade conhecida

Escrever a definição formal (seção 2) como vinheta curta e verificar à mão os casos-limite:

- com dispersão nula, φ_D = φ_F = φ_T = 0;
- com G = 0 em todas as espécies, φ_A = 0;
- com uma espécie só, φ_T = 0;
- se o ambiente pré-mudança e a mudança forem iguais em todos os sítios, os imigrantes não
  carregam genes diferentes e φ_F ≈ 0;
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

### Fase 4: escrita

Dois produtos possíveis, a decidir depois da fase 2:

1. um artigo de métodos com o índice e a função;
2. um artigo de teoria com o resultado da pergunta 27.

As revistas mais frequentes no tema 11 foram Proc. R. Soc. B, PNAS e Oikos.

---

## 5. Hipóteses

São expectativas tiradas da literatura citada, a serem testadas, não resultados.

- **H1.** φ_A cai e φ_D sobe com a conectividade. É a troca entre adaptação local e triagem de
  espécies de Urban et al. (2011) e o padrão de detecção de Pantel & Hermann (2026).
- **H2.** φ_F muda de sinal: é positivo quando as fontes já estão pré-adaptadas e negativo,
  por afogamento gênico, com dispersão alta a partir de fontes mal adaptadas (Durkee et al.
  2024; Thompson & Fronhofer 2019).
- **H3.** No nível da comunidade, φ_T cresce com a riqueza e a conectividade, e φ_A pode ser
  negativo por monopolização (Thompson & Fronhofer 2019). No nível da população, φ_T é
  negativo.
- **Pergunta aberta, sem hipótese.** Não achei base na literatura lida para prever se a rede
  de rio difere da grade com a mesma conectividade média.

---

## 6. Riscos

- **A partição depende das definições.** Ela muda com a linha de base, v(∅), e com o que
  "desligar" quer dizer: congelar ou zerar G; imigrante bloqueado que morre ou que fica em
  casa. Mitigação: reportar a sensibilidade às duas alternativas de cada escolha.
- **Interações grandes.** Quando A × F ou A × T forem grandes, as frações sⱼ perdem
  interpretação isolada. Por isso as interações entram sempre no resultado.
- **Pareamento fraco depois de t₀** aumenta a variância. Mitigação: mais réplicas ou fluxos
  de números aleatórios separados por processo, se o piloto mostrar que é preciso.
- **Concorrência.** Christie et al. (2026) podem ter uma proposta quantitativa que eu não vi,
  porque li só o resumo. O passo 1 da fase 4 é ler o texto completo.
- **Custo.** 12 conjuntos × réplicas × células do fatorial. O piloto da fase 1 decide o tamanho.

---

## Referências

DOIs conferidos com `resolve_references` do OpenAlex em 2026-12-24, todos com correspondência
exata.

- Brown, J. H. & Kodric-Brown, A. 1977. Turnover rates in insular biogeography: effect of
  immigration on extinction. Ecology. doi:10.2307/1935620
- Chevan, A. & Sutherland, M. 1991. Hierarchical partitioning. Am. Stat.
  doi:10.1080/00031305.1991.10475776
- Christie, M. R., Fitzpatrick, S. W. & Searle, C. L. 2026. Which rescue to the rescue?
  Disentangling demographic, evolutionary, and genetic rescue. Trends Ecol. Evol.
  doi:10.1016/j.tree.2026.08.010 (só o resumo foi lido)
- Collins, S. & Gardner, A. 2009. Integrating physiological, ecological and evolutionary
  change: a Price equation approach. Ecol. Lett. doi:10.1111/j.1461-0248.2009.01340.x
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
- Pantel, J. H. & Hermann, R. J. 2026. Detection of eco-evolutionary dynamics in communities
  using joint species distribution models. Ecol. Lett. doi:10.1111/ele.70270
- Shapley, L. S. 1953. A value for n-person games. Em: Contributions to the Theory of Games II.
  Princeton University Press. doi:10.1515/9781400881970-018 (DOI da reedição digital)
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
