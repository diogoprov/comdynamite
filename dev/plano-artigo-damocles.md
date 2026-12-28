# Plano: artigo sobre montagem local e regimes de diversificação (DAMOCLES)

Escrito em 2026-11-09; atualizado no mesmo dia com as decisões do Diogo e a etapa E1
(seção 4). Documento interno de trabalho. Cada bloco de simulação e de análise empírica só
começa depois de aprovado. Não confundir com
`dev/notas-artigo-taxas.md`, que trata de taxas de evolução de traits.

## 1. Pergunta e enquadramento

**Pergunta.** As taxas de colonização (γ) e de extinção local (μ) das comunidades locais
diferem entre regimes de diversificação, além do que a própria história de especiação já
explica?

**Por que agora.** Reijenga et al. (2026) estenderam o DAMOCLES para vários clados ao mesmo
tempo. Eles mostraram que clados de diversificação rápida têm proporcionalmente menos
espécies em simpatria e atribuíram isso só à história de especiação: γ e μ eram constantes
entre clados, e o modelo global venceu o modelo por família por AIC. Ninguém testou se γ e μ
mudam *dentro* de uma árvore, acompanhando regimes ou taxas de diversificação estimados por
outro método. É essa a ponte que o pacote passou a fazer (PRs #39, #40, #44 e #56), com:

- regimes e covariáveis de ramo em `damocles_fit()`;
- ajustes sobre configurações do posterior em `damocles_samples()`;
- teste contra partições aleatórias em `damocles_partition_test()`;
- taxas de ponta e de ramo com `dr_rates()` e os exemplos de BAMM e ClaDS.

A busca bibliográfica de 2026-11-09 (OpenAlex, Scholar Gateway e Undermind) não encontrou
precedente para essa integração.

**Precedente por passo:**

- o ajuste compartilhado já tem precedente direto (Reijenga et al. 2026);
- a simpatria tem análogos em DEC e GeoSSE;
- LRT e intervalos por perfil são inferência padrão;
- a novidade está em regimes e covariáveis vindos de BAMM e ClaDS, na propagação do
  posterior, no teste de partições e na diluição por regressão.

**Formato (decidido em 2026-11-09): artigo único para a AmNat.** Os métodos (seção 3)
entram como suporte, com as simulações em apêndice, e a pergunta biológica conduz o texto.
Consequência: Benício et al. (2021) sozinho, com n = 14, não sustenta a inferência de um
artigo da AmNat. A escala da Mata Atlântica (E6, com o ATLANTIC AMPHIBIANS) passa a fazer
parte do artigo, e Benício vira o caso com amostragem padronizada e contraste costa contra
interior. O risco de revisores de métodos e de ecologia cobrarem coisas diferentes continua;
a mitigação é um apêndice de simulações completo e um texto principal centrado na pergunta.

## 2. Dados

Tudo em `data-raw/` no checkout principal, sem commit. A pasta `data-raw` está no
`.Rbuildignore`. Licenças a respeitar antes de qualquer redistribuição.

| Conjunto | Onde | Conteúdo | Situação |
|---|---|---|---|
| Benício et al. (2021) | `data-raw/benicio2021/` (Dryad, doi:10.5061/dryad.sf7m0cg65) | presença e ausência de anuros em 14 áreas protegidas (7 no interior, 7 na costa), coordenadas, `geo_frogs.txt`, modos reprodutivos, scripts (GeoSSE, BioGeoBEARS) | baixado |
| Árvores de Benício | mesma pasta | `tree_pyron_112_species` e `tree_feng_112_species` (casam 112/112 com a matriz); `tree_pyron_248_species` e `tree_feng_248_species` (NEXUS, 97 árvores), com 95–96/112 por sinônimos (*Hypsiboas* → *Boana*, *Scinax*) | baixado |
| Portik et al. (2023) | `data-raw/portik2023/` (OSF 3cbsh) | árvore datada por TreePL, 5.326 pontas, binária e ultramétrica, mais 100 bootstraps datados | baixado; o OSF só diz "copyright Daniel Portik, 2023", sem licença aberta: **não redistribuir** |
| Vasquez-Restrepo (2024, preprint) | Figshare doi:10.6084/m9.figshare.24894363 (CC BY 4.0) | BAMM em 100 árvores totalmente amostradas de anfíbios; DR; presença e ausência da IUCN | só a parte de anfíbios, extraída do zip de 6,7 GB por intervalos de bytes, em `data-raw/vasquez2024/` (cerca de 1,2 GB): event data, `mcmc_out` e árvore de cada uma das 100 corridas, `Amphibians_SAMPLED TREES.nex`, taxas por espécie (BAMM, ES, FP) e comprimentos de ramo |
| ATLANTIC AMPHIBIANS (Vancine et al. 2018) | `af-frogs-climate-rarity/data/raw/atlantic_amphibians/`; também no `atlanticr` | 1.163 sítios, 17.626 registros | disponível; esforço amostral heterogêneo |

### 2.1 Casamento de nomes com a árvore do Portik (feito em 2026-11-09)

- Feito por `data-raw/benicio2021_trees.R`, que escreve `data-raw/benicio2021_taxonomy.csv`
  (nome na árvore de 248, nome na matriz, nome canônico, nome no Portik, ação, nota). O nome
  canônico é o do Portik quando existe, senão um nome corrigido; a matriz casa com as árvores
  por `comm_name` → `name`.
- Das 248: 202 casam direto, 34 por renomeação (gênero gramatical em *Boana*, grafias,
  *Hylomantis granulosa*, *Phantasmarana boticariana*, *Scinax perereca*) e 12 são
  enxertadas, 10 delas nas comunidades: *Adenomera* sp. J, *Aplastodiscus* sp. 5,
  *Bokermannohyla izecksohni*, *Dendrophryniscus* sp., *Fritziana* aff. *fissilis*,
  *Ischnocnema* sp1–sp3, *Phantasmarana* aff. *boticariana*, *Paratelmatobius* aff.
  *cardosoi*, *Phrynomedusa dryade*, *Rhinella fernandezae*.
- Enxerto: no ramo-tronco do ancestral comum (no Portik) das espécies do pool que formam o
  clado-irmão na árvore de Benício, na mesma altura relativa entre esse ancestral e o pai.
  Sempre sobre o pool de 248, que contém os clados-irmãos de todas, e depois podado.
- *Ischnocnema guentheri* C1, C3 e C4 (decidido em 2026-11-09): linhagens ainda sem nome e
  com divergências antigas, tratadas como *Ischnocnema* sp1, sp2 e sp3. Enxertadas como
  táxons distintos; separam-se de *I. henselii* a cerca de 20–23 Ma na árvore resultante.

### 2.2 Definição do pool regional (decisão central)

- Com a árvore de 112 espécies, o pool é a união das 14 comunidades: nenhuma espécie está
  ausente de todos os sítios. Isso condiciona o DAMOCLES a linhagens que colonizaram algum
  lugar e tende a superestimar γ.
- **O pool de 248 não é um pool regional.** O README do Dryad descreve o alinhamento como
  as sequências das 248 espécies usadas no RAxML, e o Diogo suspeita que as 136 espécies a
  mais entraram por terem sequências no GenBank, para apoiar a inferência. A lista confirma:
  inclui espécies do Nordeste, como *Adelophryne baturitensis*, e da Amazônia. Serve como
  análise de sensibilidade, não como pool principal.
- **Pool regional (decidido em 2026-11-09): Mata Atlântica da Serra do Mar e do interior,
  incluindo as regiões de Cerrado.** Operacionalizado como os anuros com nome válido nos 447
  sítios do ATLANTIC AMPHIBIANS no estado de São Paulo, que cobrem costa, Serra do Mar e
  interior, e contêm as 14 áreas. Ficam de fora *Rana catesbeiana* (introduzida) e
  *I. guentheri*: os registros paulistas do complexo são tomados como as linhagens sp1–sp3,
  que entram pelas comunidades, para não contar o complexo duas vezes. Somam-se as 10
  espécies das comunidades sem nome válido no ATLANTIC AMPHIBIANS. Total: 222 espécies
  (`data-raw/benicio2021_regional_pool.csv`).
  - 199 casam com o Portik (com *Ololygon* → *Scinax*, *Pithecopus* → *Phyllomedusa*,
    *Phantasmarana* e gênero do epíteto);
  - 9 são enxertos guiados pela árvore de Benício;
  - 14 são enxertadas em ponto uniforme sobre os ramos do clado dos congêneres, sorteado de
    novo em cada árvore. Para as ex-*Ololygon*, o clado é o grupo *catharinae* (21 pontas,
    32 Ma). A mais frequente é *Scinax hiemalis* (41 sítios); as demais têm de 1 a 6 sítios.
  - Limite: os registros sem nome válido (526 em SP) ficam de fora; "sp." e "aff." de estudos
    diferentes não são comparáveis.
  - Falsas ausências: o Diogo lembrou que o ATLANTIC AMPHIBIANS seleciona estudos para
    reduzir falsas ausências. O que os metadados (Vancine et al. 2018, MetadataS1, seção
    "Research methods") descrevem como critério de inclusão:
    - entram só estudos que amostraram comunidades de anfíbios;
    - ficam fora descrições de espécies e trabalhos de distribuição de um único táxon;
    - ficam fora estudos sem composição de espécies detalhada ou sem coordenadas.

    Não encontrei nos metadados limiar de duração nem de método. O esforço é registrado
    como a duração total do estudo em meses: média de 14,3 meses, desvio de 14,1, de menos
    de 1 a 191. Os autores dizem que essa medida superestima o esforço real, e a relação
    entre riqueza e esforço é fraca (R² = 0,12). Os campos `effort_months`, `active_methods`
    e `passive_methods` permitem uma análise de sensibilidade com filtros mais estritos.
- Plano:
  - pool regional como análise principal;
  - pools de 112 e de 248 como sensibilidade;
  - a simulação S6 quantifica o viés esperado.
- Costa e interior: o DAMOCLES assume um único pool. Duas formas, a comparar:
  - (a) pool combinado com região como regime de γ e μ nos ramos terminais, o que exige
    estender `regimes` para depender da comunidade, não só do ramo (ver 3.8);
  - (b) ajustes separados por região, comparados por LRT contra o modelo compartilhado.

## 3. Lacunas metodológicas e simulações

Todas em `data-raw/`, um script por bloco, com:

- `RNGkind("L'Ecuyer-CMRG")`, `CORES` por variável de ambiente e `.rds` por cenário
  (pontos de retomada);
- `message()` de progresso por cenário;
- nenhum `repeat` sem limite de tentativas (lição da seção 7 da validação, que travou por
  cerca de 6 h).

Árvores simuladas com `treeshapesim` ou com processos de nascimento e morte com mudanças de
taxa (pacotes GPL só em `data-raw/`).

Os tempos abaixo são **estimativas grosseiras**, a medir num piloto antes de cada bloco.

### S1. Erro tipo I com diversificação heterogênea (prioridade máxima)

- **Pergunta:** o teste de regime rejeita γ constante só porque a árvore tem mudanças de
  taxa de especiação?
- **Desenho:**
  - árvores com 1–3 mudanças de λ (razão 2–4×), com 112 e 250 pontas;
  - comunidades simuladas com γ e μ constantes;
  - n = 14 e n = 40 comunidades.
- **Regimes testados:**
  - (i) os verdadeiros;
  - (ii) os estimados, com DR por ramo (barato), ClaDS (moderado) e BAMM num subconjunto
    de cerca de 50 réplicas (caro).
- **Saída:** proporção de rejeição pelo χ² e pelas partições aleatórias, com IC binomial.
  Meta: 5%.
- Estimativa: 1–2 dias de CPU com 6 núcleos, sem BAMM.

**Resultado S1, testes de razão de verossimilhança (10/11/2026; `data-raw/s1_type1_shifts.R`,
AWS spot, 9000 réplicas em 38 min numa m7i.48xlarge, após duas tentativas interrompidas):**

- Desenho executado: `sim_shift_tree()` com 112 ou 250 pontas, 1 ou 3 mudanças de λ, razão 2
  ou 4, mais controle com razão 1; comunidades com γ = 5 e μ = 1 em todos os ramos; 14 ou 40
  comunidades; 500 réplicas por cenário (18 cenários).
- Regimes verdadeiros, γ e μ livres (`vary = "both"`): rejeição a 5% entre 0,020 e 0,060.
- Regimes verdadeiros, só γ: entre 0,034 e 0,068.
- DR por ramo como covariável de γ: entre 0,036 e 0,066.
- Nenhum IC de Clopper–Pearson fica inteiramente acima de 5%; o teste não é liberal com
  mudanças de taxa na árvore. Com 250 pontas e 3 mudanças, `both` é conservador (0,020 [0,010,
  0,036] e 0,024 [0,012, 0,042] com 14 comunidades).
- Sem convergência: 21 de 9000 réplicas (todas com 3 mudanças); nenhum erro.
- Pendente: regimes estimados (ClaDS, BAMM).

**Resultado S1, teste contra partições aleatórias (10/11/2026; MODE=partition, 50 réplicas por
cenário, 49 partições aleatórias, `vary = "both"`; `data-raw/s1_partition.rds`):**

- **Liberal com 1 mudança de λ.** Rejeição a 5%: 0,12–0,40 nos cenários com 1 mudança
  (média 0,285 com razão 2 ou 4); mesmo nos controles com razão 1 (mudança sem efeito em λ):
  0,12 [0,045, 0,243] com 112 pontas e 0,22 [0,115, 0,360] com 250. Cresce com a razão
  (razão 4: 0,30–0,40).
- Com 3 mudanças: 0,000–0,120 (média 0,055), sem excesso claro.
- O χ² do mesmo ajuste (dentro de `damocles_partition_test()`, 4 inícios) fica em 0,000–0,120
  (média 0,048 com efeito em λ): o problema é a distribuição nula das partições aleatórias,
  não o ajuste.
- Interpretação (inferência, não testada): as partições aleatórias são pareadas pelo número de
  ramos (tolerance 2) e afastadas da verdadeira (max_overlap 0,25), mas o clado com mudança de λ
  tem outra estrutura temporal (ramos curtos, coroa profunda, nasce cedo pelo limiar de
  3 a n/4 linhagens); o LR do clado verdadeiro não é permutável com o de clados aleatórios do
  mesmo tamanho. É justamente o uso pretendido (regimes de BAMM/ClaDS), então o teste, como
  está, não serve para S1–S2 com clados de mudança de λ.
- Caminhos: (a) parear clados aleatórios também por comprimento total de ramos ou idade da
  coroa; (b) trocar o nulo por bootstrap paramétrico (simular comunidades com as taxas
  constantes estimadas e reajustar com a partição verdadeira), permutável por construção;
  (c) reportar só o χ², que está calibrado.
- Custo: o teste de partição levou ~2,5 vezes o extrapolado e sofreu interrupções spot a cada
  10–30 min (23 relançamentos); custo total do S1 estimado em ~US$ 40 (sem acesso ao Cost
  Explorer para confirmar).

**Resultado S1, teste de partição v3 (14/11/2026; depois do PR #76: `random_regimes()` exclui
partições equivalentes à testada e o p conta só partições aleatórias distintas; 99 sorteios,
50 réplicas por cenário, AWS on-demand c7i.8xlarge, run `comdynamite-s1-partition3`;
`data-raw/s1_partition.rds`):**

- **O excesso com 1 mudança sumiu.** Rejeição a 5% nos cenários com 1 mudança: 0,000–0,065
  (antes 0,12–0,40). A interpretação acima (clado com mudança não permutável com clados
  aleatórios) fica superada: boa parte do excesso vinha de partições aleatórias equivalentes à
  verdadeira entrando no nulo.
- **Mas, com 1 mudança, o nulo quase não existe.** Mediana de 3 partições distintas por réplica
  (máximo 47); 79 de 500 réplicas sem nenhuma (sem p), e 325 com menos de 19, que não podem
  rejeitar a 5% (p mínimo 1/(k+1)). A rejeição baixa é, em boa parte, falta de resolução.
- **Com 3 mudanças:** mediana de 93–98 partições distintas; rejeição 0,042–0,191. O cenário 112
  pontas, razão 2, 14 comunidades fica acima de 5% (0,191 [0,091, 0,333]); 112, razão 4, 40
  comunidades, 0,111 [0,037, 0,241].
- **Nas réplicas com ≥ 19 partições distintas** (as que podem rejeitar), a rejeição é 0,083
  [0,037, 0,158] com 1 mudança (n = 96) e 0,081 [0,055, 0,115] com 3 (n = 356): levemente
  liberal.
- O χ² do mesmo ajuste: 0,000–0,120, média 0,047; continua calibrado.
- Conclusão: o teste de partição, como está, não serve para regimes com uma mudança (poucas
  partições comparáveis na árvore) e é levemente liberal quando há partições suficientes.
  Para o artigo, os caminhos (b) bootstrap paramétrico e (c) reportar o χ² ganham peso; o (a)
  não resolve a falta de partições com 1 mudança.
- Execução: 900 réplicas numa c7i.8xlarge on-demand, de 11/11 a 14/11 (~3 dias de máquina);
  nenhum erro.

**Resultado S1, bootstrap paramétrico, rodada reduzida (14/11/2026; PR #99,
`damocles_partition_test(n_rand = 0, n_boot = 49)`; só os 10 cenários com 1 mudança, 50
réplicas cada; spot c7i.48xlarge, run `comdynamite-s1-boot1`; `data-raw/s1_boot.rds`):**

- **Calibrado.** Rejeição a 5% de 0,000 a 0,100 por cenário; agregada, 24/500 = 0,048
  [0,031, 0,071] (IC exato binomial). A distribuição dos p é uniforme (46–55 réplicas por
  decil).
- O χ² das mesmas réplicas: 27/500 = 0,054 [0,036, 0,078]. Os dois concordam.
- Nenhum ajuste falhou (49 de 49 bootstraps válidos em todas as réplicas; zero erros).
- O bootstrap resolve a falta de resolução do teste de partição com 1 mudança: sempre há
  p, com mínimo 1/50.
- Ressalva de interpretação: o bootstrap testa o mesmo nulo do χ² (taxas constantes no
  modelo DAMOCLES), só que com a distribuição do LR simulada em vez da assintótica. Ele não
  isola o efeito do regime de uma má especificação genérica, que era a motivação do teste de
  partição. Aqui o χ² já estava calibrado, então o ganho é de robustez, não de correção.
- Execução: 500 réplicas em ~2 h numa c7i.48xlarge spot, sem interrupções; custo estimado
  em ~US$ 5 (não confirmado no Cost Explorer).
- Os cenários com 3 mudanças foram rodados depois (abaixo). Continua pendente o poder (S2),
  para saber se o bootstrap perde poder em relação ao χ².

**Resultado S1, bootstrap paramétrico, desenho completo (15/11/2026; cenários com 3 mudanças
adicionados, run `comdynamite-s1-boot3`; os 18 cenários estão em `data-raw/s1_boot.rds`):**

| Mudanças | Réplicas | Bootstrap (rejeição a 5%) | χ² (mesmas réplicas) |
|---|---|---|---|
| 1 | 500 | 0,048 [0,031, 0,071] | 0,054 [0,036, 0,078] |
| 3 | 400 | 0,048 [0,029, 0,073] | 0,038 [0,021, 0,061] |

- Com 3 mudanças, a rejeição por cenário vai de 0,00 a 0,08. O cenário em que o teste de
  partição v3 era liberal (112 pontas, razão 2, 14 comunidades: 0,191) dá 0,08 no bootstrap
  e 0,08 no χ², dentro do esperado para n = 50.
- Os p do bootstrap são uniformes nos dois blocos (77–87 réplicas por quintil com 3
  mudanças). Nenhum erro, e 49 de 49 bootstraps válidos em todas as 900 réplicas.
- **Conclusão do S1:** sob diversificação heterogênea e taxas de montagem constantes, o LR
  do DAMOCLES está calibrado tanto pelo χ² quanto pelo bootstrap paramétrico. O teste de
  partição aleatória não serve com 1 mudança e é levemente liberal com 3. Para o artigo:
  χ² como teste principal, bootstrap paramétrico como checagem de robustez, e o teste de
  partição como diagnóstico, não como teste de significância. Isso supõe que o bootstrap não
  perde poder demais, o que o S2 tem de mostrar.
- Execução com 3 mudanças: 400 réplicas, ~14 h de c7i.48xlarge spot em três instâncias
  (duas interrupções spot; uma delas sem relançamento porque o SSO expirou de madrugada).
  Custo estimado em ~US$ 30 (não confirmado no Cost Explorer). Cada réplica com 3 mudanças
  custa ~10 vezes uma com 1 mudança.

### S2. Poder

Desenho revisado em 15/11/2026, depois do S1 (script `data-raw/s2_power.R`):

- Regimes verdadeiros (conhecidos); regimes estimados ficam para o S3. Árvore como no S1
  (`sim_shift_tree()`, uma mudança que dobra λ), sorteada de novo até o clado focal ter a
  fração pedida das pontas (±20%). Taxas de base do S1 (γ = 5, μ = 1); no regime focal, γ, μ
  ou ambos multiplicados pela razão (ambos: a mesma razão, ocupação parecida, mais turnover).
- **Camada A (χ²):** n {5, 10, 14, 20, 40} × pontas {112, 250} × razão {1,1; 1,25; 1,5; 2; 3} ×
  efeito {γ, μ, ambos}, fração 0,25 (150 cenários), mais a fração 0,1 e 0,5 em 112 pontas,
  n {14, 40}, efeito em γ (20 cenários). 200 réplicas; testes p_both (df 2), p_gamma e p_mu (df 1) e a
  razão estimada. O tamanho (razão 1) vem do S1. 50 pontas cortadas (nenhum caso real).
- **Camada B (bootstrap contra χ², mesmas árvores e comunidades):** 112 pontas, n {14, 40},
  as cinco razões, efeito em γ, fração 0,25 (10 cenários); 100 réplicas, 49 simulações.
- Caso de Benício: n = 14 com 112 e 250 pontas, nas duas camadas.

**Piloto (15/11/2026, local, 18 núcleos):** 8 cenários × 6 réplicas do χ² com razão 2 e 2
cenários × 2 réplicas do bootstrap.

- Tempo por réplica: χ² ~5 s com 112 pontas e ~10 s com 250, quase sem efeito de n; bootstrap
  ~40 s em 24 núcleos. Nenhum erro, nenhuma falha de convergência.
- Custo: camada A ~41 h de processo (~2,6 h local com 16 processos; ~15–20 min numa
  c7i.48xlarge); camada B ~7 h local ou <1 h numa 48xlarge. Na AWS spot, as duas juntas ficam
  em ~US$ 3–5 com a subida das instâncias.
- **Com razão 2 e efeito em γ, o poder já é 1 com n = 5** (6/6 réplicas, nos dois tamanhos de
  árvore). Efeito em μ com n = 40: 2–3 de 6. A razão estimada fica perto de 2 (1,84–2,14).
  Com essas taxas, a curva só vai mostrar alguma coisa em razões pequenas e no efeito em μ.
  Por isso as razões 1,1 e 1,25 entraram nas duas camadas (decisão de 15/11/2026): 170
  cenários × 200 réplicas no χ² e 10 × 100 no bootstrap.

**Resultados (16/11/2026, AWS spot; `data-raw/s2_power.rds` e `data-raw/s2_boot.rds`).**
Camada A: 34.000 réplicas, ~177 h de processo (mediana de 12 s por réplica com 112 pontas e
26 s com 250), nenhum erro nem falha de convergência. Camada B: 1.000 réplicas, nenhum erro.
Poder a 5%, fração focal 0,25; linhas n, colunas razão; teste correspondente ao efeito
(γ → p_gamma, μ → p_mu, ambos → p_both).

Efeito em γ:

| n | 112 pontas: 1,1 | 1,25 | 1,5 | 2 | 3 | 250 pontas: 1,1 | 1,25 | 1,5 | 2 | 3 |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0,05 | 0,18 | 0,52 | 0,96 | 1 | 0,11 | 0,36 | 0,86 | 1 | 1 |
| 10 | 0,12 | 0,36 | 0,81 | 1 | 1 | 0,14 | 0,62 | 0,98 | 1 | 1 |
| 14 | 0,14 | 0,48 | 0,95 | 1 | 1 | 0,22 | 0,77 | 1 | 1 | 1 |
| 20 | 0,16 | 0,62 | 1 | 1 | 1 | 0,28 | 0,90 | 1 | 1 | 1 |
| 40 | 0,27 | 0,88 | 1 | 1 | 1 | 0,50 | 0,99 | 1 | 1 | 1 |

Efeito em μ:

| n | 112 pontas: 1,1 | 1,25 | 1,5 | 2 | 3 | 250 pontas: 1,1 | 1,25 | 1,5 | 2 | 3 |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0,04 | 0,04 | 0,05 | 0,10 | 0,18 | 0,04 | 0,05 | 0,05 | 0,12 | 0,30 |
| 10 | 0,04 | 0,06 | 0,10 | 0,12 | 0,44 | 0,04 | 0,06 | 0,10 | 0,20 | 0,52 |
| 14 | 0,06 | 0,06 | 0,09 | 0,16 | 0,50 | 0,04 | 0,06 | 0,06 | 0,28 | 0,60 |
| 20 | 0,06 | 0,05 | 0,10 | 0,26 | 0,62 | 0,06 | 0,06 | 0,09 | 0,36 | 0,74 |
| 40 | 0,06 | 0,09 | 0,16 | 0,39 | 0,87 | 0,04 | 0,10 | 0,20 | 0,49 | 0,92 |

Efeito nos dois (mesma razão), p_both:

| n | 112 pontas: 1,1 | 1,25 | 1,5 | 2 | 3 | 250 pontas: 1,1 | 1,25 | 1,5 | 2 | 3 |
|---|---|---|---|---|---|---|---|---|---|---|
| 5 | 0,04 | 0,11 | 0,34 | 0,76 | 0,99 | 0,04 | 0,22 | 0,74 | 0,97 | 1 |
| 10 | 0,06 | 0,20 | 0,63 | 0,99 | 1 | 0,12 | 0,39 | 0,90 | 1 | 1 |
| 14 | 0,10 | 0,25 | 0,81 | 0,98 | 1 | 0,12 | 0,58 | 0,98 | 1 | 1 |
| 20 | 0,09 | 0,37 | 0,90 | 1 | 1 | 0,15 | 0,72 | 1 | 1 | 1 |
| 40 | 0,15 | 0,72 | 1 | 1 | 1 | 0,32 | 0,94 | 1 | 1 | 1 |

- **γ é bem detectado; μ, não.** Com γ = 5 e μ = 1, a ocupação esperada é γ/(γ + μ) ≈ 0,83, e
  multiplicar μ por 1,5 só a leva a ≈ 0,77. Com n = 14, a razão 1,5 em γ dá 0,95–1, e a razão
  3 em μ dá 0,50–0,60. Árvores maiores ajudam mais que dobrar n entre 5 e 10.
- **O teste livre nos dois (df 2) custa pouco:** p_both fica 0,05–0,10 abaixo do teste de uma
  taxa quando só uma muda.
- **Os testes de uma taxa não atribuem a taxa.** Com efeito só em γ, o teste que libera só μ
  rejeita quase tanto (112 pontas, n = 14: 0,34 com razão 1,25 e 0,87 com 1,5). Com efeito em
  μ, o teste de γ também rejeita (0,43 com razão 3). Um p_gamma ou p_mu significativo indica
  que os regimes diferem, não qual taxa muda; para isso é preciso comparar os modelos γ e μ
  entre si (AIC ou LRT não aninhado), o que ainda não testamos.
- **Fração focal:** com 112 pontas e efeito em γ, a fração 0,1 perde poder (n = 14, razão
  1,25: 0,26 contra 0,48 com 0,25); 0,5 quase não ganha (0,55).
- **Razão estimada sem viés para γ** (mediana/verdadeira entre 0,99 e 1,01). Para μ a mediana
  também fica perto do verdadeiro (0,94–1,03), mas 953 das 10.200 réplicas com efeito em μ
  (428 delas com n = 5) têm μ estimado na fronteira (zero) num dos regimes, com razão < 0,1 ou
  > 10. μ é pouco identificável com poucas comunidades.
- **Bootstrap contra χ² (camada B):** concordam (tabela abaixo; razões 2 e 3 dão 1 nos dois).
  O χ² rejeita sozinho em 26 réplicas e o bootstrap sozinho em 5; com 49 simulações, o p
  mínimo do bootstrap é 0,02, o que explica parte da diferença.

| n | razão | bootstrap | χ² |
|---|---|---|---|
| 14 | 1,1 | 0,15 | 0,13 |
| 40 | 1,1 | 0,14 | 0,21 |
| 14 | 1,25 | 0,35 | 0,41 |
| 40 | 1,25 | 0,68 | 0,76 |
| 14 | 1,5 | 0,86 | 0,88 |
| 40 | 1,5 | 1 | 1 |

- **Caso de Benício (n = 14):** diferenças de 50% em γ entre regimes são detectadas com
  segurança (0,95 com 112 pontas, 1 com 250); de 25%, com 0,48–0,77. Diferenças em μ só
  aparecem se forem de ~3 vezes, e mesmo assim com poder ~0,5–0,6.
**Camada C: qual taxa mudou (16/11/2026, local, 16 processos, 109 min;
`data-raw/s2_compare.rds`, `MODE=compare`).** Os quatro modelos (constante, γ livre, μ livre,
ambos livres) reajustados nas mesmas árvores e comunidades da camada A (mesmas sementes; os
p_gamma conferem exatamente). n {5, 14, 40} × 112 e 250 pontas × as cinco razões × os três
efeitos, fração 0,25, 100 réplicas (9.000), nenhum erro. Os modelos γ e μ têm o mesmo número
de parâmetros, então escolher o de maior verossimilhança é o mesmo que escolher por AIC.

Acerto da taxa entre as réplicas em que o melhor modelo de uma taxa rejeita o constante
(LRT, 5%):

| efeito | pontas | 1,1 | 1,25 | 1,5 | 2 | 3 |
|---|---|---|---|---|---|---|
| γ | 112 | 0,80 | 0,84 | 0,95 | 0,98 | 1 |
| γ | 250 | 0,78 | 0,93 | 1 | 1 | 1 |
| μ | 112 | 0,47 | 0,52 | 0,66 | 0,65 | 0,71 |
| μ | 250 | 0,44 | 0,61 | 0,57 | 0,70 | 0,74 |

- **Efeito em γ detectado é atribuído a γ** em 78–84% das vezes com razão 1,1 e em 95–100%
  com razão ≥ 1,5.
- **Efeito em μ detectado vai para γ em ~30% das vezes,** mesmo com razão 3; com razões
  pequenas o acerto é o do acaso. Sem sinal, a escolha pende para γ (59% das réplicas com
  razão 1,1, somando os três efeitos).
- **Por AIC entre os quatro modelos,** o efeito em μ só é preferido na maioria das réplicas
  com n = 40 e razão 3 (0,65 com 112 pontas, 0,75 com 250); com n = 14 e razão 3, 0,39–0,51.
- **Ambas livres contra o melhor modelo de uma taxa (LRT, df 1):** quando só uma taxa muda,
  rejeita em 0–8% (perto do nominal). Quando as duas mudam, o modelo γ quase sempre vence o
  μ, e a mudança em μ só é detectada com razões grandes: 0,23–0,32 com razão 3 e n = 14,
  0,55–0,69 com razão 3 e n = 40.
- **Comparação com o DDGeoSSE** (Soewongsono & Landis 2026, preprint lido em 16/11/2026):
  lá também o efeito sobre a extinção é o menos preciso, com outro modelo e inferência por
  deep learning; os classificadores deles acertam 73–87% da presença de cada efeito. Os
  desenhos não são comparáveis número a número.
  - **Versão publicada (Syst. Biol., doi:10.1093/sysbio/syag085, PDF lido em 16/11/2026):**
    cobertura dos intervalos conformalizados de 80% em 79–81% para todos os parâmetros
    (Fig. 5, p. 36 do PDF), mas a inclinação estimado × verdadeiro do efeito sobre a
    extinção fica em ~0,12 (contra ~0,42–0,45 dos outros efeitos; lido da figura); os
    autores dizem que os classificadores detectam se o efeito existe, mas não estimam seu
    valor (p. 45), e atribuem isso à extinção, não à arquitetura (pp. 45–46). Falsos
    positivos entre processos de até ~0,30 (Fig. 6). Não modelam amostragem incompleta
    nem detecção imperfeita (pp. 48–49), escala só regional, e não citam DAMOCLES nem Pigot
    & Etienne (2015). Para o artigo: o paralelo sustenta enquadrar μ como "presença do
    efeito" e não magnitude; a detecção imperfeita (S6b) é um diferencial. Referências
    da lista deles a considerar (copiadas da lista, não conferidas no Crossref): Etienne,
    Pigot & Phillimore (2016, Methods Ecol. Evol. 7:1092–1099); Swiston & Landis (2025,
    Syst. Biol. 74:282–300).

- **Conclusão do S2:** o χ² continua como teste principal (o bootstrap não muda o poder). No
  artigo:
  - reportar o poder por taxa;
  - um teste de uma taxa não atribui o efeito; a atribuição a γ é confiável com efeitos de
    pelo menos 50%, e a atribuição a μ não é (~30% de erro mesmo com razão 3);
  - enquadrar a pergunta empírica como "γ difere entre regimes?" e "a dinâmica local difere
    entre regimes?", e tratar μ como secundário, com intervalos por perfil em vez de
    decisão por teste.
- **Benício como banco de prova (conversa de 16/11/2026):**
  - **Origem das listas (conferido em 16/11/2026, Métodos de Benício et al. 2021):**
    amostragem própria e padronizada, de dezembro de 2014 a fevereiro de 2017, 27 dias por
    área (9 por ano, em três anos), seis sítios reprodutivos por área (duas poças, dois
    riachos, dois transectos em mata), com busca acústica, coleta de girinos e busca visual.
  - **Sobreposição com o ATLANTIC AMPHIBIANS** (sítios a até 15 km de cada área; script em
    scratchpad, a passar para `data-raw/`): todas as 14 áreas têm sítios por perto (o mais
    próximo a 0–14 km; em dez áreas a menos de 2 km). Em quatro
    áreas os registros vêm do mesmo projeto: PEVA (Benício & Da Silva 2017) e PECU, PESB e
    PESV (Da Silva et al. 2017a, Serra do Mar, 2014–2017). Essas quatro ficam fora da
    comparação (circular). Nas outras dez, os estudos do ATLANTIC AMPHIBIANS são
    independentes (1987–2015); seis delas (EECA, EEAS, EEJA, FEENA, EESB, PECB) têm sítio a
    menos de 2 km, e quatro a 4,7–14,1 km (EEIT, EEJI, PETAR, PEJU).
  - Comparar as listas das dez áreas independentes com as dos sítios correspondentes do
    ATLANTIC AMPHIBIANS para estimar a omissão (parametriza a detecção imperfeita).
    Ressalvas: os sítios não são idênticos (distância de corte a decidir), os períodos
    diferem (turnover temporal real se confunde com omissão) e Benício também omite
    espécies, então a comparação dá discordância, não omissão absoluta;
  - **Resultado (16/11/2026, `data-raw/benicio2021_omission.R` e `.rds`).** Fração da
    união das duas listas ausente de cada uma, somando as áreas:

    | corte | áreas | ausente do ATLANTIC AMPHIBIANS | ausente de Benício | Jaccard |
    |---|---|---|---|---|
    | 2 km | 6 | 0,30 (mediana 0,28) | 0,14 (mediana 0,13) | 0,46–0,65 |
    | 15 km | 10 | 0,21 (mediana 0,12) | 0,27 (mediana 0,25) | 0,12–0,81 |

    - Com 2 km (sítios praticamente no mesmo lugar, um ou dois estudos por área), as listas
      do ATLANTIC AMPHIBIANS deixam de fora ~30% das espécies das duas listas juntas, o
      dobro de Benício. O caso extremo é o PECB: 21 espécies só em Benício (muitas de
      riacho e de serapilheira, como *Cycloramphus*, *Ischnocnema*, *Paratelmatobius*),
      contra 8 só no ATLANTIC AMPHIBIANS.
    - Com 15 km, mais estudos entram e a lacuna do ATLANTIC AMPHIBIANS cai para 21%, mas
      as espécies de fora da área inflam o que falta em Benício (27%). O PEJU (um sítio a
      14 km, 13 espécies contra 43) mostra que um sítio distante não serve.
    - Parte da discordância é taxonômica e não omissão: pares como *Scinax similis*/*S.
      fuscomarginatus*, *Physalaemus olfersii*/*P. lateristriga* e *Scinax alter*/*S.
      littoralis*/*S. tymbamirim* aparecem trocados entre as listas da mesma área. Não
      foram resolvidos à mão.
    - **Implicação:** para listas do ATLANTIC AMPHIBIANS, uma taxa de falsa ausência por
      espécie presente de ~0,2–0,3 é um ponto de partida realista para a simulação de
      detecção (variante do S6). Como μ já é o parâmetro mal identificado (S2), esse viés
      pode dominar a estimativa de μ no E6; γ deve ser menos afetado, mas isso precisa ser
      simulado. Filtrar sítios por esforço (2.2) e agregar estudos por localidade são as
      mitigações óbvias a testar;
  - diagnóstico espacial com γ e μ por comunidade contra distância;
  - geografia real das 14 áreas para desenhar o S5.

### S3. Integração do posterior (o ponto metodologicamente aberto)

Hoje `damocles_samples()` resume por "proporção de amostras com p < 0,05" e β mediano. A
diluição já mostrada com o ClaDS (β mediano das amostras 0,22; MAP 1,64; verdadeiro 2)
torna esse resumo inadequado para covariáveis contínuas.

Estimadores a comparar:

- (a) mediana por amostra, o atual;
- (b) taxas médias do posterior por ramo como covariável;
- (c) **verossimilhança integrada sobre configurações**: L̄(θ) = (1/K) Σ_k L(θ | config_k),
  maximizada uma vez. É natural para regimes discretos do BAMM e propaga a incerteza das
  configurações em vez de resumi-la. A ressalva a checar é que as configurações do BAMM
  foram amostradas condicionalmente à árvore, e não aos dados de comunidade;
- (d) correção de erro nas variáveis (SIMEX ou calibração de regressão) para covariáveis
  contínuas, usando a variância posterior por ramo.

Métricas: viés e RMSE de β, cobertura dos intervalos por perfil, erro tipo I e poder.

Entregável provável: um argumento `integrate = TRUE` (ou uma função nova) que implemente
(c), e uma recomendação documentada para (b) ou (d). Isso vira código no pacote, com testes,
num PR próprio.

#### Posterior sintético (16/11/2026, `data-raw/s3_integration.R` e `.rds`)

Desenho: árvores do S2 (112 pontas, regime focal com 0,25 das pontas), μ = 1, n = 14 ou 40,
K = 20 configurações, 100 réplicas por cenário, 1.600 réplicas em 86 min sem erros nem falhas
de convergência.

- **Regimes**: γ = 5 no fundo e 5 × razão (1 ou 1,5) abaixo do shift. Em cada amostra, o shift
  cai no ramo certo com probabilidade p_right (0,7 ou 0,4); senão cai num vizinho (pai, filho
  ou irmão).
- **Covariável**: log x browniano (DP 0,5 entre ramos), γ = 5 (x/média geométrica)^β, β = 0
  ou 1. Centro do posterior m = log x + N(0, s), amostras m + N(0, s), com s = 0,3 ou 0,7
  (0,7 é o DP posterior médio do exemplo do ClaDS).
- **Estimadores**:
  - oráculo;
  - (a) mediana por amostra, com rejeição quando o p mediano é menor que 0,05;
  - (b) configuração resumo (regime por maioria, média posterior de log x);
  - (c) verossimilhança integrada (logsumexp sobre as K configurações);
  - (d) SIMEX sobre (b), só para a covariável: λ = 1 e 2, três sorteios cada, extrapolação
    quadrática a −1.

Resultados (mediana do efeito; rejeição a 5%):

- **Regimes: o deslocamento do shift para ramos vizinhos quase não importa.**
  - Todos os estimadores são praticamente não viesados. Com razão 1,5 e p_right = 0,4, as
    medianas vão de 1,44 a 1,53, contra 1,48–1,53 do oráculo; o RMSE fica a no máximo 0,03 do
    oráculo.
  - Tamanho: 0,02–0,06 em todos.
  - Poder com n = 14 e p_right = 0,4: oráculo 0,94, (a) 0,85, (b) 0,90, (c) 0,91. Com n = 40,
    0,95–1 em todos.
  - Com p_right = 0,7, (a), (b) e o oráculo coincidem: a maioria das amostras acerta o ramo,
    então a configuração resumo é a verdadeira.
  - A verossimilhança integrada não traz ganho que justifique o custo (K ajustes por avaliação
    da verossimilhança).
- **Covariável: a diluição é forte, e nenhum estimador a remove por completo.** Para β = 1
  (oráculo 0,99–1,01):

  | s | (a) por amostra | (b) resumo | (c) integrada | (d) SIMEX |
  |---|---|---|---|---|
  | 0,3 | 0,69 | 0,81 | 0,74 | 0,93–0,97 |
  | 0,7 | 0,28–0,29 | 0,43–0,44 | 0,34–0,35 | 0,65–0,70 |

  - O RMSE segue a mesma ordem: com s = 0,7, 0,72 para (a), 0,57 para (b), 0,65 para (c) e
    0,37 para (d).
  - Com β = 0, nenhum estimador tem viés. O RMSE do SIMEX é cerca de 1,5 a 3 vezes o dos
    outros, porque a extrapolação amplia a variância. Os testes ficam conservadores
    (rejeição de 0 a 0,05).
  - Com β = 1, o poder é 1 em todos os estimadores. **O teste da covariável sobrevive à
    diluição; o que se perde é a magnitude**, o mesmo padrão do DDGeoSSE publicado.
  - A integrada fica entre (a) e (b). Promediar verossimilhanças sobre configurações ruidosas
    não corrige o erro nas variáveis.
  - A extrapolação quadrática do SIMEX subcorrige quando a confiabilidade é baixa. Com
    s = 0,7, a confiabilidade é 0,25/(0,25 + 0,49) ≈ 0,34.
- **Ressalva de desenho.** O posterior sintético é centrado em m sem encolhimento, o
  equivalente a um prior plano: ignora que os log x vêm de uma população com DP 0,5.
  - Um posterior hierárquico como o do ClaDS encolhe m em direção à média, e a regressão
    sobre a média posterior (regressão de calibração) tende a reduzir a atenuação.
  - O exemplo do ClaDS é coerente com isso, mas é um caso só: MAP 1,64 e mediana por amostra
    0,22 para β verdadeiro 2.
  - Os números acima são, portanto, o pior caso para (b) e (d). A validação com ClaDS real
    em ~20 árvores decide quanto da diluição sobra.
- **Não medido**: cobertura de intervalos por perfil (fica para a validação).

Consequências para o pacote e o artigo (interpretação minha, a confirmar com a validação):

1. Regimes do BAMM: usar a configuração resumo (b), ou relatar (a) e (b). `integrate = TRUE`
   perde prioridade.
2. Covariável contínua: interpretar o teste, não a magnitude de β. Se a magnitude importar,
   usar SIMEX sobre a média posterior e relatar a estimativa como limite inferior.
3. O resumo atual de `damocles_samples()` (mediana de β por amostra) é o pior estimador de
   magnitude nos dois cenários de ruído. A documentação deve recomendar (b) no lugar dele.

#### Validação com posteriores reais do ClaDS2 (18/11/2026, `data-raw/s3_clads_validation.R` e `.rds`)

Desenho:

- 16 árvores de `RPANDA::sim_ClaDS` (λ0 = 0,1, μ0 = 0,5, σ = 0,2, α = 0,95,
  113 pontas), com as taxas verdadeiras por ramo guardadas.
- Ajuste `fit_ClaDS(model_id = "ClaDS2")` em blocos de 2.500 iterações (thin 20), até
  R-hat (percentil 95) < 1,05 ou 30.000 iterações; cerca de 25 h por árvore em 16 processos.
- Comunidades simuladas como na seção anterior: γ = 5·exp(β(log x − média)), μ = 1,
  β ∈ {0, 1}, n ∈ {14, 40}, 10 réplicas por árvore, K = 20 amostras do posterior.

Convergência: **nenhuma árvore convergiu**. Todas chegaram ao teto, com R-hat no percentil
95 entre 1,80 e 2,32 e máximo entre 2,6 e 4,5. Os resultados abaixo usam posteriores mal
misturados. É o que um usuário obtém com um orçamento realista, mas não necessariamente o
que o ClaDS2 entrega quando converge.

Qualidade do posterior por árvore:

- Correlação entre média posterior e log taxa verdadeira: mediana 0,39 (de −0,01 a 0,69).
- Inclinação da verdade sobre a média posterior: mediana 0,37 (de −0,01 a 1,11). Abaixo
  de 1, ou seja, o posterior não encolhe o bastante.
- Cobertura dos intervalos de 95%: de 0,85 a 0,99.
- O piloto anterior (uma árvore, 5.000 iterações, cor = 0,70, inclinação 0,98) foi
  otimista: corresponde às melhores árvores daqui (4, 9).

Estimadores (mediana de β estimado; rejeição a 5%):

| n | β | oráculo | por amostra | resumo (b) | MAP | integrada | SIMEX |
|---|---|---|---|---|---|---|---|
| 14 | 0 | 0,00 | 0,00 | 0,02 | 0,03 | 0,00 | 0,02 |
| 40 | 0 | 0,00 | 0,00 | 0,00 | −0,01 | 0,00 | −0,01 |
| 14 | 1 | 1,00 (1,00) | 0,10 (0,36) | 0,32 (0,68) | 0,25 (0,62) | 0,25 (0,80) | 0,83 |
| 40 | 1 | 1,00 (1,00) | 0,09 (0,69) | 0,30 (0,91) | 0,24 (0,80) | 0,23 (0,98) | 0,70 |

Tamanho do teste com β = 0: oráculo 0,04; por amostra 0; resumo 0,03–0,05; MAP 0,04–0,06;
integrada 0,03–0,06.

Leitura:

- A diluição é pior que no posterior sintético com s = 0,7: o resumo (b) recupera ~30% de β.
- Por árvore, o β estimado pelo resumo acompanha a inclinação de calibração
  (r = 0,91) e não o R-hat (r = −0,20). É diluição de regressão clássica, governada
  pela informação que o posterior tem sobre as taxas por ramo.
  - Na árvore 1, o posterior não tem informação (cor ≈ 0) e β estimado é negativo.
- **Com posterior real, o teste perde poder.** Com n = 14, o resumo rejeita em 68% e a
  integrada em 80%; com n = 40, 91% e 98%. A mediana por amostra fica em 36% e 69%.
  - A integrada passa a ser o melhor teste, ao contrário do posterior sintético.
- O SIMEX chega perto de β na mediana, mas varia muito entre árvores. O intervalo de 10% a
  90% vai de 0,1 a 2,2, e a árvore 1 dá −0,94. Não serve como estimativa pontual.
- Não sei separar quanto da baixa informação vem da falta de convergência e quanto é
  limite do ClaDS2 com 113 pontas. Para separar, seria preciso rodar cadeias até convergir
  (custo de dias) ou usar mais pontas.

Consequências (interpretação minha; substitui a lista anterior onde conflita):

1. Covariável contínua vinda do ClaDS: usar a verossimilhança integrada para o teste e
   relatar o resumo (b) como limite inferior da magnitude. Não interpretar β por amostra.
   ⚠️ O χ² desse teste não vale com ocupação sobredispersa (S8d): usar o bootstrap filogenético.
2. Relatar, ao lado de qualquer resultado, a correlação entre réplicas do posterior
   (ou a variância posterior relativa à variância entre ramos) como medida de confiabilidade.
3. `integrate = TRUE` volta a ter prioridade para covariáveis contínuas. Para regimes do
   BAMM, a conclusão anterior (resumo (b)) continua, porque não foi testada aqui.
4. No artigo, esta é a principal limitação da camada de covariáveis: o sinal macroevolutivo
   chega muito diluído quando as taxas por ramo vêm de um posterior pouco informativo.

### S4. Calibração do teste de partições aleatórias

- Indício atual: 0,10 de rejeição no cenário nulo com 40 réplicas e 0,17 num teste menor.
- 500 réplicas do nulo (com e sem diversificação heterogênea) e variação de `tolerance`,
  `max_overlap` e `n_rand`.
- Se o teste for liberal, avaliar:
  - mid-p;
  - restringir o sorteio a clados com idade de coroa parecida, além do tamanho;
  - mais partições por réplica.

**Fechado sem rodada própria (22/11/2026, decisão do Diogo).** O S1 v3 e o bootstrap do S1
já respondem à pergunta do S4, e uma rodada focada custaria ~800 horas-núcleo (piloto
local: 19 sorteios em 1,75 min com 1 mudança em 112 pontas; com 3 mudanças, mais de 8 min
sem terminar) para refinar um teste que não será o principal.

- Evidência usada:
  - com 1 mudança, o nulo quase não existe (mediana de 3 partições distintas);
  - com partições suficientes, o teste é levemente liberal (~0,08);
  - o χ² (0,047–0,054) e o bootstrap paramétrico (0,048) estão calibrados.
- Decisão para o artigo:
  - χ² como teste principal;
  - bootstrap paramétrico como checagem de robustez;
  - partições aleatórias só como diagnóstico, com a ressalva de resolução e de leve
    liberalidade nos Métodos.
- Não avaliados: mid-p, pareamento por idade de coroa, `tolerance`, `max_overlap` e
  `n_rand`. Ficam como trabalho futuro, só se um revisor pedir o teste de partição como
  evidência principal.

### S5. Dependência espacial entre comunidades

- O ajuste compartilhado trata as comunidades como independentes, dada a árvore. Sítios
  próximos compartilham história de colonização, e o LRT tende a ficar anticonservador.
- **Simulação:** comunidades em blocos que compartilham os estados até um tempo de
  separação t_s, e só então evoluem independentemente. t_s = 0 equivale a comunidades
  independentes.
- **Avaliar:**
  - inflação do LRT em função de t_s;
  - bootstrap em blocos de sítios (por região, ou por agrupamento espacial) como correção;
  - partições aleatórias com reamostragem em blocos.
- Com Benício, os blocos naturais são as duas regiões.

#### Diagnóstico em Benício (16/11/2026, `data-raw/s5_benicio_spatial.R` e `.rds`)

- 14 comunidades na árvore de 112 espécies (melhor árvore, altura reescalada para 1), taxas
  compartilhadas, 999 conjuntos de 14 comunidades simuladas independentes com as taxas
  ajustadas. Regiões: interior (latitude ao norte de 23° S, sete áreas) e costa/Serra do Mar
  (sete áreas).

  | estatística | observado | nulo, IC 95% |
  |---|---|---|
  | Jaccard médio entre pares | 0,31 | 0,15–0,18 |
  | Jaccard dentro da região − entre regiões | 0,43 | −0,02–0,02 |
  | Mantel r (Jaccard × distância), todos os pares | −0,62 | −0,21–0,22 |
  | Mantel r dentro das regiões | −0,16 | −0,31–0,32 (p = 0,14) |

- A dependência é regional (as duas regiões quase não compartilham espécies); dentro de cada
  região não há declínio detectável com a distância (só 21 pares por região).
- As taxas diferem entre regiões (LRT 66,9, 2 gl, p ≈ 3 × 10⁻¹⁵). No interior, γ = 3,75 e
  μ = 12,2; na costa, as duas vão ao infinito (presença sem sinal filogenético). O ajuste
  conjunto também vai a taxas enormes (γ ≈ 5000, μ ≈ 12700): com as 14 comunidades e o pool
  de 112, o modelo trata a ocupação como sorteio por espécie.
- Interpretação (minha): filtragem ambiental e biogeografia (interior com Cerrado × floresta
  costeira) somadas ao pool mal especificado (S6), mais do que história de colonização
  compartilhada em escala fina; com esses dados as duas não se separam.

#### União esperada × observada (20/12/2026, `data-raw/benicio2021_union_check.R` e `.rds`)

Pedida pela ressalva do S6 sobre os dados reais. Para cada pool (112, 222, 248):
- melhor árvore reescalada à altura 1, e matriz 14 × 112 completada com zeros para as
  espécies do pool nunca observadas;
- ajuste constante compartilhado e ajuste por região (interior × costa, como acima);
- 999 conjuntos de 14 comunidades simuladas independentes com as taxas ajustadas (por
  região: sete com as taxas de cada região);
- p bilateral de Monte Carlo (o mínimo possível é 0,002).

| pool | γ, μ compartilhados | união obs. (sim., IC 95%) | singletons obs. (sim.) | em ≥ 10 sítios obs. (sim.) | Jaccard obs. (sim.) |
|---|---|---|---|---|---|
| 112 | 4968, 12 660 | 112 (108–112) | 37 (2–11) | 7 (0–1) | 0,31 (0,15–0,18) |
| 222 | 2411, 14 540 | 112 (**187–205**) | 37 (47–73) | 7 (0) | 0,31 (0,07–0,09) |
| 248 | 13 920, 95 420 | 112 (**200–221**) | 37 (62–89) | 7 (0) | 0,31 (0,06–0,08) |

- A riqueza média por sítio (31,6) é reproduzida em todos os casos (p ≥ 0,95), o que é
  esperado, porque é ela que fixa γ/(γ + μ).
- **A ressalva do S6 se confirma.** Com os pools de 222 e de 248, o modelo espera que 196 e
  211 espécies apareçam em ao menos um sítio, mas só 112 aparecem (p = 0,002). Separar as
  taxas por região não muda nada: 196 e 211 de novo.
- **Mesmo o pool de 112 falha**, em estatísticas que não dependem do pool:
  - 37 espécies em um único sítio contra 2–11 esperadas;
  - 7 espécies em 10 ou mais sítios contra 0–1 esperadas;
  - Jaccard 0,31 contra 0,15–0,18.
  O ajuste por região também falha nas três.
- **Por que as taxas vão ao infinito.** Perfil da verossimilhança, multiplicando γ e μ pelo
  mesmo fator (razão fixa): ΔlogL = 0 entre 0,1× e 10× a estimativa. No pool de 112 é −1,4
  em 0,01× e −11,5 em 0,001×; no de 222, −1,8 e −22,4. Só a ocupação γ/(γ + μ) é
  identificada; a escala das taxas, não, exceto por um limite inferior (γ da ordem de 25 a
  50 na altura 1). No ótimo, cada espécie está presente em cada sítio com a mesma
  probabilidade e de forma independente, e a árvore não informa nada.

**Interpretação (minha):**
- Os dados têm uma heterogeneidade de ocupação entre espécies (muitas raras, algumas quase
  onipresentes) e uma estrutura regional que o DAMOCLES com taxas únicas não gera. A
  verossimilhança "resolve" isso indo para o regime rápido, sem sinal filogenético.
- As ~110 espécies do pool de 222 nunca observadas não são ausências do processo modelado.
  São, em boa parte, espécies que não ocorrem nessas áreas (estrutura espacial do estado de
  São Paulo). O pool regional como está não é o pool do processo.

**Consequências para o plano** (a decidir com o usuário):
1. **Pool por região.** Definir o pool de cada região (interior e costa) pelas espécies do
   ATLANTIC AMPHIBIANS dentro de uma distância das áreas daquela região, e não pelo estado
   todo. Repetir esta checagem com esses pools antes de qualquer teste de regime.
2. **Esta checagem vira diagnóstico obrigatório (PPC).** União, singletons, espécies
   difundidas e Jaccard devem acompanhar todo ajuste no caso de estudo (E3/E5), e
   possivelmente entrar como função do pacote.
3. **As simulações S1–S6 usam γ = 5, μ = 1** (regime lento, com sinal filogenético). O ajuste
   empírico está no regime rápido. Os poderes e tamanhos do S2/S6 só valem para os dados
   reais se um pool regional bem definido trouxer as taxas para um regime parecido. Se não
   trouxer, é preciso rodar S2 num regime calibrado pelos dados.
4. **Heterogeneidade entre espécies:** se nem o pool por região reproduzir os singletons e as
   espécies difundidas, os regimes e a covariável de ramo (E2) são justamente os candidatos
   para explicá-la. Nesse caso, a checagem deve ser repetida com o melhor modelo de regime e
   com covariável, e não só com o constante.

#### Pool por região (20/12/2026, `data-raw/benicio2021_union_region.R` e `.rds`)

Consequência 1 acima. Para cada região (interior e costa, sete áreas cada), o pool tem duas
partes:
- as espécies observadas nas sete áreas;
- os anuros do ATLANTIC AMPHIBIANS em sítios a até d km de pelo menos uma das áreas, restritos
  às 222 espécies da árvore regional. Registros fora dela são contados e excluídos: 0 a 1 no
  interior; 2 a 18 na costa, conforme d.

Com d = 25, 50 e 100 km, e d = 0 como referência (só a união observada), a árvore regional é
podada ao pool e reescalada à altura 1. Ajuste constante às sete comunidades, 999 conjuntos
simulados de sete; "difundidas" são as espécies em ≥ 5 das 7 áreas.

| região | d (km) | pool | γ, μ | ΔlogL a 0,01× | união obs. (sim.) | singletons obs. (sim.) | difundidas obs. (sim.) | Jaccard obs. (sim.) |
|---|---|---|---|---|---|---|---|---|
| interior | 0 | 37 | 141, 90 | −82 | 37 (36–37) | **7 (0–2)** | 18 (11–22) | **0,59 (0,38–0,51)** |
| interior | 25 | 59 | 9,2, 13,7 | −347 | **37 (54–59)** | 7 (4–15) | **18 (2–10)** | **0,59 (0,20–0,29)** |
| interior | 50 | 62 | 10,2, 16,8 | −325 | **37 (56–62)** | 7 (5–17) | **18 (1–8)** | **0,59 (0,18–0,27)** |
| interior | 100 | 67 | 9,3, 16,7 | −331 | **37 (59–66)** | 7 (7–20) | **18 (0–7)** | **0,59 (0,17–0,25)** |
| costa | 0 | 89 | 6870, 8200 | −2,5 | 89 (85–89) | **35 (3–13)** | **27 (8–21)** | **0,49 (0,26–0,34)** |
| costa | 25 | 157 | ~10⁶ | 0 | **89 (130–145)** | 35 (36–59) | **27 (0–6)** | **0,49 (0,12–0,18)** |
| costa | 50 | 178 | 9225, 31 250 | −2,1 | **89 (140–158)** | **35 (49–72)** | **27 (0–5)** | **0,49 (0,11–0,15)** |
| costa | 100 | 202 | 7690, 30 600 | −2,3 | **89 (149–171)** | **35 (61–87)** | **27 (0–3)** | **0,49 (0,09–0,13)** |

Em negrito, p = 0,002 (o mínimo), exceto costa 25 km, singletons (p = 0,03).

- **Interior:** com pool do ATLANTIC, a escala das taxas passa a ser identificada (ΔlogL de
  −325 a −347 a 0,01×). γ ≈ 9–10 e μ ≈ 14–17 na altura 1: um regime lento, da mesma ordem das
  simulações S1–S6. Mesmo assim, a união esperada (57–63) passa muito da observada (37); o
  modelo também espera muito menos espécies difundidas e um Jaccard muito menor.
- **Costa:** a 25 km o ATLANTIC já dá 157 espécies (Serra do Mar), e as taxas continuam no
  regime rápido, sem escala identificada. A união esperada vai de 138 a 160, contra 89.
- **Até a união observada (d = 0) falha** em singletons e Jaccard nas duas regiões. Logo, a
  falha não vem só do pool.

**Por que o modelo constante não pode reproduzir isso (estrutural, conferido no código):**
- Com taxas constantes numa árvore ultramétrica, a probabilidade marginal de presença numa
  comunidade é a mesma para todas as espécies: depende só de γ, μ, da altura e do estado da
  raiz (`root = "both"` sorteia 0 ou 1 com 1/2).
- Como as comunidades são independentes, a ocupação de cada espécie entre as n áreas é
  Binomial(n, p) com o mesmo p para todas.
- A filogenia correlaciona espécies dentro de uma comunidade, mas não muda essa marginal.
- Logo, a distribuição de frequência de ocupação, e com ela os singletons, as difundidas e o
  Jaccard médio, é fixada só pela riqueza média. Os dados são muito sobredispersos em relação
  a isso: espécies quase onipresentes ao lado de muitas raras ou ausentes.

**Interpretação (minha):**
- A sobredispersão da ocupação entre espécies é o sinal que regimes ou covariáveis de ramo
  precisam explicar. Só taxas que variam entre ramos dão p diferente entre espécies. Isso
  reposiciona o E3/E5: a pergunta "a diversificação explica a persistência local?" vira, em
  parte, "regimes e DR, BAMM ou mudança fenotípica reduzem essa sobredispersão?".
- O excesso de união esperada nos pools do ATLANTIC mistura três coisas que esta checagem não
  separa:
  - (a) a mesma sobredispersão: o modelo espalha a ocupação por todas as espécies;
  - (b) detecção e esforço: Benício tem seis sítios de reprodução por área, e no S6b a
    discordância entre as listas foi de 14% a 27% da união (`benicio2021_omission.rds`, 2 e
    15 km);
  - (c) um pool por distância que inclui espécies de outros habitats (altitude, bromélias,
    riachos da Serra do Mar), sobretudo na costa.

**Próximo passo proposto:** repetir esta checagem com os modelos com covariável de ramo
(DR, mudança fenotípica e BAMM, já prontos no E2) e com regimes, no interior com pool de 25 a
50 km, onde a escala é identificada. A pergunta é se algum deles traz singletons, difundidas
e Jaccard para dentro do intervalo simulado. O ClaDS2 está no S8d.

#### Covariáveis de ramo e regimes (20/12/2026, `data-raw/benicio2021_union_covariates.R` e `.rds`)

Feito no interior, com pools de 0, 25 e 50 km, como acima.
- **Modelos:** constante; DR, taxa de mudança fenotípica e λ médio do BAMM como `edge_covariate`
  em γ, em μ e nos dois; regimes da melhor configuração do BAMM (árvore 1 de Vasquez-Restrepo)
  com γ e μ por regime.
- **Transporte para a árvore podada:** a covariável é a média geométrica ponderada pelo
  comprimento dos ramos originais que o ramo junta; o regime é o do ramo mais baixo.
- **Taxa fenotípica:** os 11 ramos terminais sem traços herdam o valor do ramo pai (opção
  "herdar" da decisão aberta do E4).
- **Estatística nova:** a variância da ocupação (número de áreas) entre as espécies do pool,
  que mede a sobredispersão diretamente.
- 999 simulações por modelo.

Observado contra o intervalo simulado de 95%, entre todos os modelos (melhor ΔAIC = 0):

| d (km) | melhor modelo (AIC) | ΔAIC do constante | variância da ocupação obs. (sim., todos os modelos) | Jaccard obs. (sim.) | união obs. (sim.) | difundidas obs. (sim.) |
|---|---|---|---|---|---|---|
| 0 | regimes do BAMM | 10,2 | 5,2 (1,0–3,4) | 0,59 (0,37–0,54) | 37 (35–37) | 18 (10–23) |
| 25 | regimes do BAMM | 14,5 | 7,6 (1,2–2,9) | 0,59 (0,19–0,31) | 37 (52–59) | 18 (1–10) |
| 50 | DR em γ e μ | 7,8 | 7,5 (1,1–2,6) | 0,59 (0,18–0,28) | 37 (55–62) | 18 (1–10) |

- **Nenhum modelo reproduz a sobredispersão.** Em todos os 33 ajustes (3 pools × 11
  modelos), a variância da ocupação, o Jaccard e os singletons (d = 0) ou a união e as
  difundidas (d = 25 e 50) ficam fora do intervalo simulado, com p = 0,002.
- O melhor modelo sobe a variância simulada só de ~2 para ~3. A observada é 5 a 8.
- **As covariáveis melhoram a verossimilhança, mas pouco o ajuste:**
  - os regimes do BAMM ganham 10 a 14 de AIC sobre o constante com d = 0 e 25;
  - DR ganha 8 com d = 50 (β em γ ≈ −0,8, ou em μ ≈ +0,8);
  - a taxa fenotípica não melhora nada (β ≈ 0 em todos os casos).
- Alguns ajustes vão a bordas: DR em γ e μ com d = 0 e 50, e λ do BAMM em γ e μ com d = 0.
  Em todos eles, as taxas vão a 10⁸–10¹⁰¹ e β a valores enormes, com regimes de taxa
  infinita ou nula. Os ganhos de AIC desses modelos não devem ser lidos como efeitos.

**Interpretação (minha):**
- A heterogeneidade de ocupação entre espécies do interior é, em sua maior parte, de nível de
  espécie e sem a estrutura ao longo dos ramos que DR, BAMM ou mudança fenotípica capturam.
  Exemplos possíveis: nicho e habitat, abundância, detectabilidade.
- O DAMOCLES com comunidades independentes trata essa heterogeneidade como ruído binomial,
  e ela não é.
- **Risco para o artigo:** os LRTs de regime e de covariável (E3/E5) estão sendo aplicados a
  um modelo que não descreve a variação principal dos dados. Por analogia com GLMs
  sobredispersos, eles tendem a ficar anticonservadores. O S1–S6 simulou sempre o próprio
  DAMOCLES e não cobre isso. Os ganhos de AIC acima não podem ser lidos como evidência de
  efeito antes dessa calibração.

**Proposta (a decidir):**
1. **S8, calibração sob sobredispersão.** Simular comunidades com ocupação heterogênea entre
   espécies que não depende dos regimes, por exemplo p da espécie tirado de uma Beta com a
   variância observada, com e sem sinal filogenético. Depois, medir o tamanho dos LRTs de
   regime e covariável e do bootstrap paramétrico do S1. Se o tamanho inflar, os testes
   empíricos passam a exigir um nulo que preserve a heterogeneidade: um bootstrap que
   reamostra espécies, ou permutações de rótulos na árvore que mantêm a ocupação de cada
   espécie.
2. **Reenquadrar a pergunta:** de "regimes de diversificação mudam γ e μ" para "a ocupação
   tem sinal filogenético além do que a diversificação explica". O teste fica contra um nulo
   que preserva a distribuição de ocupação observada.
3. ClaDS nesta mesma checagem: feito em 28/12, com o mesmo padrão (S8d).

#### Simulação (16/11/2026, `data-raw/s5_spatial.R` e `.rds`)

- Árvores do S2 (112 pontas, regime focal com 0,25 das pontas, γ = 5, μ = 1), 200 réplicas por
  cenário, 4800 no total (55 min, 16 núcleos), sem erros nem falhas de convergência.
  - **História compartilhada:** blocos (n = 14: dois de sete; n = 40: quatro de dez) que
    compartilham estados e resultados de especiação até a idade de separação a_s ∈ {∞, 0,2,
    0,1, 0,05, 0,02}. Correlação dos estados das pontas dentro do bloco ≈ 0,14, 0,25, 0,48 e
    0,7 (0,11 entre blocos).
  - **Regiões com taxas diferentes:** dois grupos de comunidades, μ × 3 ou × 10 no segundo
    (em toda a árvore), mais um teste estratificado (taxas de fundo e efeito de regime livres
    por grupo, verossimilhanças somadas).
- **Tamanho (sem efeito), LRT de γ / μ / ambos a 5%:**

  | a_s | n = 14 | n = 40 |
  |---|---|---|
  | ∞ | 0,06 / 0,05 / 0,05 | 0,03 / 0,05 / 0,05 |
  | 0,2 | 0,09 / 0,08 / 0,08 | 0,07 / 0,07 / 0,06 |
  | 0,1 | 0,12 / 0,12 / 0,12 | 0,22 / 0,28 / 0,27 |
  | 0,05 | 0,34 / 0,29 / 0,39 | 0,32 / 0,41 / 0,46 |
  | 0,02 | 0,47 / 0,36 / 0,58 | 0,44 / 0,44 / 0,60 |

- **História compartilhada infla muito o teste de regime,** e mais com n maior (mais
  comunidades por bloco = mais pseudorreplicação). A estimativa da razão de γ continua sem
  viés (mediana 0,96–1,07 sem efeito; 1,47–1,56 com efeito 1,5). O poder cai pouco
  (n = 14: 0,93 → 0,77 com a_s = 0,02).
- **Taxas diferentes entre regiões não inflam o teste:** 0,03–0,06 com μ × 3 ou × 10, tanto
  no teste conjunto quanto no estratificado (0,03–0,08). A heterogeneidade entre grupos de
  sítios, sozinha, não é o problema.
- **Implicações para o E6:**
  - o perigo é a dependência por história compartilhada entre sítios próximos, não a
    diferença de taxas entre regiões. No ATLANTIC AMPHIBIANS, com centenas de sítios e
    muitos pares a poucos km, a pseudorreplicação é provável; o teste χ² com todas as
    comunidades não é confiável sem correção;
  - correções a avaliar (camada B do S5): (i) agregar sítios em células ou localidades, o
    que também reduz a falsa ausência (S6b); (ii) bootstrap paramétrico com simulação em
    blocos, com a_s estimado da similaridade observada dentro dos blocos; (iii)
    verossimilhança composta com ajuste do LRT por blocos (Chandler & Bate 2007, Biometrika,
    doi:10.1093/biomet/asm015, verificado no Crossref), viável com muitos blocos, inútil com os dois de
    Benício; (iv) bootstrap em blocos espaciais, idem;
  - com Benício (dois blocos), nenhuma correção por reamostragem funciona; o caso só serve
    como ilustração, com o teste estratificado por região como análise principal.

#### Camada B: correções (16/11/2026, `data-raw/s5_corrections.R` e `.rds`)

- n = 40 comunidades em blocos de 2, 4 ou 10 (20, 10 ou 4 blocos), a_s ∈ {∞, 0,1, 0,05,
  0,02}, efeito nenhum ou γ × 1,5; 200 réplicas por cenário, 4800 no total (64 min), sem
  erros. Para os testes de 1 gl de γ e de μ:
  - **ingênuo:** LRT contra χ²₁ com todas as comunidades;
  - **subamostra:** uma comunidade sorteada por bloco;
  - **Chandler & Bate (2007):** LRT dividido por λ = c′H⁻¹JH⁻¹c / c′H⁻¹c (sanduíche por
    blocos, scores numéricos), contra χ²₁ ("CB") e contra F(1, G − 1) ("CB-F").
- **Tamanho do teste de γ (sem efeito), ingênuo / subamostra / CB / CB-F:**

  | blocos | a_s = ∞ | 0,1 | 0,05 | 0,02 |
  |---|---|---|---|---|
  | 20 | 0,06 / 0,07 / 0,10 / 0,07 | 0,03 / 0,06 / 0,03 / 0,02 | 0,07 / 0,03 / 0,05 / 0,05 | 0,12 / 0,05 / 0,05 / 0,03 |
  | 10 | 0,04 / 0,04 / 0,08 / 0,06 | 0,10 / 0,04 / 0,10 / 0,06 | 0,18 / 0,09 / 0,11 / 0,06 | 0,27 / 0,03 / 0,08 / 0,07 |
  | 4 | 0,05 / 0,05 / 0,14 / 0,07 | 0,22 / 0,04 / 0,16 / 0,10 | 0,36 / 0,08 / 0,12 / 0,04 | 0,38 / 0,06 / 0,09 / 0,02 |

- **Poder do teste de γ (efeito 1,5), subamostra / CB-F:** 20 blocos 0,98 / 0,99–1;
  10 blocos 0,82–0,88 / 0,91–1; 4 blocos 0,42–0,54 / 0,32–0,96 (cai com a dependência).
- **λ acompanha a dependência:** mediana ~0,8–1 sem blocos, 1,7 / 2,9 / 5,4 com a_s = 0,02
  e blocos de 2 / 4 / 10.
- **Para μ o ajuste falha:** o CB-F de μ rejeita 0,07–0,26 sem efeito, já 0,08–0,10 com
  comunidades independentes (μ perto da fronteira deixa H mal estimada). Com efeito em γ, o
  λ de μ vai a ~10⁻⁷ (o modelo de μ vai à fronteira) e o teste de μ ajustado rejeita quase
  sempre: o ajuste herda e piora a falta de atribuição do S2. A subamostra fica calibrada
  para μ (0,02–0,07), com pouco poder.
- **Conclusões:**
  - para γ, o ajuste de Chandler & Bate com referência F(1, G − 1) segura o tamanho em
    0,02–0,10 com 4 a 20 blocos e mantém quase todo o poder com ≥ 10 blocos; é a correção
    principal para o E6 (blocos espaciais no ATLANTIC AMPHIBIANS, que terá dezenas);
  - a subamostra (uma comunidade por bloco) é calibrada em todos os cenários e serve de
    análise de robustez, inclusive para μ;
  - para μ, sem correção confiável por sanduíche: reportar como secundário (intervalos por
    perfil sobre subamostras), coerente com a conclusão do S2;
  - falta: como definir os blocos nos dados reais (agrupamento espacial com raio a
    escolher) e checar o ajuste com blocos de tamanho desigual. Implementar o ajuste no
    pacote (`damocles_fit()` ou função nova) só depois do S3.

### S6. Pool mal especificado

- Simular com um pool verdadeiro de 250 espécies e ajustar com:
  - (i) o pool verdadeiro;
  - (ii) a união das espécies observadas (como a árvore de 112).
- Medir o viés em γ, μ e β, e o efeito no teste de regime.

#### Resultados (20/12/2026, `data-raw/s6_pool.R` e `.rds`)

Desenho:

- Pool verdadeiro de 250 espécies; árvores e comunidades como no S2/S6b (regime focal com
  0,25 das pontas), n = 14 ou 40, 200 réplicas por cenário.
- Cada réplica é ajustada duas vezes, pareada (mesma árvore, mesmas comunidades):
  - (i) com o pool verdadeiro, as espécies nunca observadas como ausências em todas as
    comunidades;
  - (ii) com a união observada: essas espécies saem da matriz e são podadas da árvore
    (`ape::keep.tip()`, ultramétrica). Se o ancestral comum das observadas fosse mais novo
    que a raiz, um ramo de raiz restauraria a idade original; isso não aconteceu em nenhuma
    réplica.
  - Na árvore podada, o regime de um ramo é o da sua ponta inferior, e a covariável é a
    média de log x ponderada pelo comprimento dos ramos originais que ele junta.
- **Duas taxas de base.** Com γ = 5 e μ = 1 (base "high", a do S2/S6b), cada comunidade tem
  ~93 das 250 espécies, e a união de 14 comunidades já tem 244 (P10–P90: 238–248). Essa
  base não imita a árvore de 112. Por isso entrou uma base "low", γ = 0,5 e μ = 1, calibrada
  num piloto: riqueza ~15; união de 134 espécies com n = 14 (115–154) e de 208 com n = 40
  (192–223). Com n = 14, a união tem ~54% do pool, perto de 112/222 em Benício.
- Efeitos: nenhum, ou razão 1,5 e 3 em γ ou em μ no regime focal (os quatro modelos da
  camada C do S2). Covariável como no S3 (log x browniano, DP 0,5, γ = base ×
  exp(β(log x − média)), β = 0 ou 1, ajuste com covariável em γ).
- 28 cenários × 200 réplicas × 2 pools: 11.200 ajustes em 220 min (14 núcleos), sem erros
  nem falhas de convergência.

**Base high (união com 97–100% do pool): nenhum efeito prático.** As taxas, as razões
entre regimes, β e as rejeições coincidem entre os dois pools. A maior diferença é com
n = 14: γ constante 1% maior e μ 6% maior na mediana pareada. A decisão do teste é a mesma em
97–100% das réplicas. Com n = 40, a união é o pool inteiro na maioria das réplicas.

**Base low.** Medianas (verdadeiro: γ₀ = 0,5, μ₀ = 1); "pareado" é a mediana da razão
união/pool verdadeiro dentro da réplica, sem efeito de regime:

| n | pool | espécies | γ constante | μ constante | ocupação γ/(γ+μ) | pareado γ | pareado μ |
|---|---|---|---|---|---|---|---|
| 14 | verdadeiro | 250 | 0,50 | 0,98 | 0,33 | | |
| 14 | união | 132 | 1,40 | 7,34 | 0,16 | 2,69 | 8,50 |
| 40 | verdadeiro | 250 | 0,50 | 0,88 | 0,36 | | |
| 40 | união | 206 | 0,58 | 1,65 | 0,26 | 1,17 | 1,81 |

- **Taxas absolutas:** com metade do pool podada, γ sai ~2,7× e μ ~8,5× maiores. A ocupação
  implícita cai à metade, e a escala das taxas sobe.
- **Tamanho dos testes (sem efeito), rejeição a 5% com IC de Wilson de 95%:**

  | n | pool | p_both | p_gamma | p_mu |
  |---|---|---|---|---|
  | 14 | verdadeiro | 0,03 (0,01–0,06) | 0,06 | 0,04 |
  | 14 | união | 0,02 (0,01–0,05) | 0,00 | 0,005 |
  | 40 | verdadeiro | 0,04 (0,02–0,08) | 0,07 | 0,05 |
  | 40 | união | **0,14 (0,09–0,19)** | 0,05 | 0,04 |

  - Com n = 14, a união torna os testes conservadores.
  - Com n = 40, o teste conjunto (df 2) fica inflado. Os testes de uma taxa ficam no nível
    nominal.
- **Razões entre regimes sem efeito:** a mediana de γ₁/γ₀ sobe de 1,11 para 2,53 com n = 14
  e de 1,02 para 1,39 com n = 40. A de μ₁/μ₀ sobe de 1,46 para 4,77 e de 0,99 para 3,48. A
  dispersão explode: com n = 14, o P90 de γ₁/γ₀ vai de 2,0 para 73. A poda cria uma diferença
  aparente entre regimes. O teste quase não rejeita porque a verossimilhança é plana.
- **Poder (teste correspondente ao efeito):**

  | efeito | razão | n | verdadeiro | união | razão estimada (verd. → união) |
  |---|---|---|---|---|---|
  | γ | 1,5 | 14 | 0,58 (0,51–0,65) | **0,11 (0,07–0,16)** | 1,62 → 2,43 |
  | γ | 1,5 | 40 | 0,93 (0,88–0,95) | 0,91 (0,86–0,94) | 1,53 → 1,58 |
  | γ | 3 | 14 | 1,00 (0,98–1,00) | 0,88 (0,83–0,92) | 3,17 → 1,55 |
  | γ | 3 | 40 | 1,00 (0,98–1,00) | 1,00 (0,98–1,00) | 3,06 → 2,79 |
  | μ | 1,5 | 14 | 0,03 (0,01–0,06) | 0,01 (0,00–0,04) | 1,42 → 5,13 |
  | μ | 1,5 | 40 | 0,08 (0,05–0,13) | 0,06 (0,03–0,10) | 1,14 → 3,65 |
  | μ | 3 | 14 | 0,14 (0,09–0,19) | 0,03 (0,01–0,06) | 4,11 → 6,79 |
  | μ | 3 | 40 | 0,42 (0,36–0,49) | 0,35 (0,29–0,42) | 3,30 → 7,74 |

  - Com n = 14 e razão 1,5 em γ, a união derruba o poder de 0,58 para 0,11. Os efeitos
    detectados são atribuídos à taxa certa em 0,64 dos casos, contra 0,91 com o pool
    verdadeiro.
  - Com razão 3, a razão estimada de γ cai para 1,55, e a mediana de μ₁/μ₀ vai a 0,48: parte
    do efeito em γ passa para μ.
  - Com n = 40 (união com ~83% do pool), o poder e a razão de γ quase não mudam.
  - Para μ, que já tinha pouco poder, a razão estimada fica inflada (3,7–7,7) mesmo com
    efeito de 1,5. Interpretar μ₁/μ₀ com o pool da união não faz sentido.
- **Covariável (β):**

  | β | n | verdadeiro: mediana (P10–P90), rejeição | união: mediana (P10–P90), rejeição |
  |---|---|---|---|
  | 0 | 14 | −0,02 (−0,22–0,23), 0,07 | 0,01 (−0,18–0,16), 0,01 |
  | 0 | 40 | 0,00 (−0,13–0,12), 0,05 | 0,00 (−0,10–0,11), 0,04 |
  | 1 | 14 | 1,04 (0,82–1,24), 1,00 | **0,56 (0,32–0,79)**, 0,90 |
  | 1 | 40 | 1,01 (0,89–1,14), 1,00 | 0,88 (0,77–1,01), 1,00 |

  - Sem efeito, a união não cria β espúrio, e o teste fica conservador com n = 14.
  - Com β = 1, a magnitude é atenuada: ~45% com n = 14 e ~12% com n = 40. O teste perde
    pouco poder (0,90 com n = 14).

**Implicações para E3/E5** (interpretação minha):

- **A árvore de 112 é o cenário low com n = 14:** união de 14 comunidades com ~50% do pool.
  O S6 prevê, com o pool de 112 contra o verdadeiro:
  - γ absoluto ~3× e μ ~8× maiores;
  - testes de regime conservadores e com pouco poder para efeitos moderados;
  - razões de γ e μ entre regimes instáveis e sem relação confiável com as verdadeiras;
  - β atenuado à metade.

  O pool de 112 fica só como sensibilidade, como já decidido em 2.2. Uma divergência entre
  112 e 222 em taxas absolutas ou razões é o esperado e não indica, por si, problema no pool
  regional.
- **Pool regional de 222 como principal:** se ele for o pool verdadeiro, o S6 mostra que é
  com ele que o teste de γ, a razão de γ e β são recuperados. Uma ressalva: o S6 só testa o
  pool pequeno demais.
- **Pool de 248:** é o erro oposto (pool grande demais, com espécies do Nordeste e da
  Amazônia que nunca poderiam colonizar os 14 sítios). O S6 não o cobre; ele fica só como
  sensibilidade, sem expectativa quantitativa de viés.
- **Taxas absolutas:** como no S6b, não reportar γ e μ como taxas biológicas. Elas mudam
  várias vezes conforme o pool, mesmo com o modelo certo.
  - O que sobrevive: o teste de γ e a sua razão com pool completo ou quase completo (base
    high; base low com n = 40).
  - Com S6b e S6 juntos: reportar razões de γ e o teste de β com o pool regional, e tratar
    μ e as magnitudes como secundárias.
- **Uma ressalva sobre os dados reais, a checar:**
  - Em Benício, a riqueza média é 31,6 por sítio, e a união de 14 sítios tem 112 das 222
    espécies.
  - Num ajuste rápido (constante, árvore melhor escalada à altura 1, feito neste piloto e
    não registrado em script), a ocupação implícita com o pool de 222 é ~0,14 e as taxas
    são muito altas (γ ~2.400, μ ~14.500).
  - No DAMOCLES, com comunidades independentes, essa ocupação daria uma união de 14 sítios
    bem maior que 50%.
  - Se isso se confirmar, os ~110 nunca observados refletem também estrutura espacial
    (espécies paulistas que não ocorrem nessas áreas), algo fora do modelo e do S6. Isso
    reforça regiões ou blocos (2.2, S5) e pede uma checagem própria: comparar a união
    esperada sob as taxas ajustadas com a observada.

### S6b. Detecção imperfeita (feito em 16/11/2026)

- `data-raw/s6_detection.R` e `.rds`: árvores e comunidades como no S2 (112 pontas, regime
  focal com 0,25 das pontas, γ = 5 e μ = 1 no fundo), n = 14 ou 40, efeito nenhum ou razão
  1,5 e 3 em γ ou em μ; 200 réplicas por cenário. Em cada réplica, cada presença vira
  ausência com probabilidade q = 0; 0,1; 0,25; 0,4, sobre a mesma árvore e as mesmas
  comunidades (pareado). Os quatro modelos da camada C do S2 em cada conjunto. Sem erros nem
  falhas de convergência em 8000 ajustes (73 min, 16 núcleos).
- **Viés das taxas absolutas, forte e previsível.** Sem efeito, a mediana de γ cai de 4,98
  (q = 0) para 3,73 (q = 0,25) e 3,00 (q = 0,4), e a de μ sobe de 0,91 para 2,13 e 2,92: a
  falsa ausência vira extinção local. Com q = 0,25, μ sai inflado ~2× e γ ~25% abaixo.
  Taxas absolutas de listas do ATLANTIC AMPHIBIANS não podem ser interpretadas sem correção.
- **O teste de regime continua calibrado.** Sem efeito, a rejeição fica em 0,04–0,09 nos
  três testes em todos os q (sem tendência com q).
- **A razão de γ entre regimes não tem viés:** com efeito em γ, a mediana de γ₁/γ₀ fica em
  1,50–1,54 (razão 1,5) e 2,92–2,98 (razão 3) em todos os q. A razão de μ é atenuada: com
  efeito em μ de razão 3, a mediana cai de 2,90–3,00 (q = 0) para 1,78–1,86 (q = 0,25).
- **Poder cai com q, mais para μ.** Teste de γ com razão 1,5: n = 14 vai de 0,92 (q = 0) a
  0,74 (q = 0,25) e 0,55 (q = 0,4); com n = 40 fica ≥ 0,95. Teste de μ com razão 3: n = 40
  vai de 0,84 a 0,62 (q = 0,25) e 0,51 (q = 0,4); n = 14, de 0,46 a 0,32 e 0,17.
- **Atribuição:** efeitos em γ detectados continuam atribuídos a γ (0,82–1); efeitos em μ
  detectados vão para μ só em 0,42–0,79 das vezes, pior com q alto.
- **Efeito espúrio em μ quando γ muda.** Com efeito forte em γ (razão 3), a falsa ausência
  cria uma diferença aparente de μ entre regimes no modelo com as duas taxas livres (mediana
  de μ₁/μ₀ de 1,6–2,4 com q > 0) e o LRT "duas taxas contra a melhor de uma" rejeita em
  0,17/0,32/0,42 (n = 40, q = 0,1/0,25/0,4), contra 0,04–0,06 sem falsa ausência. Com razão
  1,5 o excesso é pequeno (≤ 0,10). Interpretação (minha, não verificada analiticamente): o
  regime com γ maior tem mais presenças a perder, e o modelo absorve essa perda como
  extinção local maior.
- **Implicações para o E6:**
  - a pergunta central (γ difere entre regimes; "a dinâmica local difere") resiste à
    detecção imperfeita: tamanho calibrado, razão de γ sem viés, poder alto com n = 40;
  - não reportar γ e μ absolutos como taxas biológicas; reportar razões entre regimes;
  - não interpretar "μ também difere" quando γ difere muito: com q ≈ 0,2–0,3 essa conclusão
    é falso positivo em ~1/3 dos casos. Uma diferença em μ só vale com γ semelhante entre
    regimes, ou com correção de detecção;
  - mitigações a testar: agregar estudos por localidade (reduz q), filtrar por esforço, ou
    um modelo de detecção dentro da verossimilhança (extensão de código, não planejada).

### S7. Incerteza de topologia e datação

- Caso empírico: repetir o ajuste principal nos 100 bootstraps datados do Portik e nas
  97 árvores da Feng.
- Simulação: só um teste rápido de que a variação entre árvores não infla o erro tipo I.

### S8. Ocupação sobredispersa (feito em 20/12/2026, `data-raw/s8_overdispersion.R` e `.rds`)

Motivação: as checagens de união e ocupação em S5 mostraram que nenhum modelo DAMOCLES
(constante, DR, taxa fenotípica, λ e regimes do BAMM) reproduz a variância da ocupação entre
espécies no interior (7,6 observada, no máximo ~3 simulada). O S1–S6 sempre simulou o próprio
DAMOCLES.

**Desenho:**
- Interior com pool de 25 km (59 espécies), melhor árvore regional podada e reescalada, com
  DR, λ médio e regimes do BAMM (5 regimes na árvore podada) reais.
- Três geradores, **nenhum com efeito de regime ou de covariável**:
  - G0, DAMOCLES constante com as taxas ajustadas aos dados (γ = 9,2, μ = 13,7). É o
    controle.
  - G1, ocupação por espécie sorteada de uma Beta(0,26; 0,42), calibrada por momentos
    (beta-binomial) na média (0,38) e na variância da ocupação observadas (ρ = 0,60). Cada
    espécie está presente em cada comunidade de forma independente. Sem sinal filogenético.
  - G2, a mesma Beta marginal, com sinal filogenético: z browniano na árvore, padronizado,
    e p = qbeta(Φ(z)).
- 7 ou 14 comunidades; 500 réplicas por cenário.
- LRT χ² contra o constante para: DR em γ, em μ e nos dois; λ do BAMM em γ e em μ; regimes
  do BAMM em γ e nos dois.
- 21.000 ajustes em 41 min, sem erros; falhas de convergência ≤ 4%.

**Tamanho (rejeição a 5%, IC de Wilson de 95%):**

| teste | G0, n = 7 | G1, n = 7 | G2, n = 7 | G0, n = 14 | G1, n = 14 | G2, n = 14 |
|---|---|---|---|---|---|---|
| DR em γ | 0,04 | **0,38** (0,34–0,43) | **0,37** | 0,05 | **0,47** | **0,55** |
| DR em μ | 0,05 | **0,41** | **0,39** | 0,05 | **0,47** | **0,53** |
| DR nos dois | 0,06 | **0,43** | **0,46** | 0,06 | **0,57** | **0,65** |
| λ do BAMM em γ | 0,05 | **0,34** | **0,65** | 0,05 | **0,52** | **0,72** |
| λ do BAMM em μ | 0,05 | **0,34** | **0,64** | 0,05 | **0,54** | **0,71** |
| regimes do BAMM em γ | 0,08 (0,06–0,11) | **0,89** | **0,99** | 0,06 | **0,98** | **1,00** |
| regimes do BAMM nos dois | 0,01 | **0,78** | **0,97** | 0,01 | **0,97** | **0,99** |

- **Controle (G0):** tamanho perto do nominal, de 0,01 a 0,08. Só os regimes em γ ficam levemente
  liberais com n = 7, e os regimes nos dois ficam conservadores. O que se vê em G1 e G2 não
  vem da árvore nem do desenho.
- **Com ocupação sobredispersa e sem nenhum sinal filogenético (G1)**, os LRTs rejeitam em
  34–43% das réplicas (covariáveis) e em 78–89% (regimes) com n = 7, e mais com n = 14. Com
  14 comunidades, a sobredispersão pesa mais: cada espécie tem mais áreas para mostrar que
  seu p é diferente.
- Com sinal filogenético na ocupação, mas não ligado à diversificação (G2), a rejeição
  chega a 0,65–0,72 para o λ do BAMM e a ~1 para os regimes.
- **G1 basta para inflar:** o modelo constante, binomial, não tem como absorver a variação
  entre espécies, e qualquer termo que dê p diferente a grupos de ramos ganha
  verossimilhança, mesmo quando os grupos são arbitrários em relação à ocupação.

**Consequências (interpretação minha):**
1. **Os LRTs χ² do E3/E5 não podem ser usados nos dados de Benício.** A variância observada
   (7,6) é a do G1/G2, e o tamanho real do teste de regimes fica perto de 0,9. Os ganhos de
   AIC de 8 a 14 das covariáveis e dos regimes em S5 são o esperado sob G1.
2. **O bootstrap paramétrico do S1 (nulo DAMOCLES constante) não corrige isso.** Ele gera
   ocupação binomial e reproduz a distribuição do G0, não a dos dados. Isso é dedução; não
   foi rodado.
3. **Um nulo válido tem de preservar a ocupação de cada espécie.** Candidatos, a testar num
   S8b:
   - (a) permutação dos rótulos das espécies na árvore. É exata sob G1, mas rejeita sob G2,
     o que é correto se a pergunta for "há sinal filogenético", e não "a diversificação
     explica";
   - (b) nulo de ocupação com sinal filogenético ajustado (G2 ajustado aos dados, com o
     parâmetro de sinal estimado), em bootstrap paramétrico. Isso testa se regimes ou
     covariáveis explicam a ocupação além do sinal filogenético geral;
   - (c) modelo com heterogeneidade por espécie dentro da verossimilhança. Isso não existe no
     DAMOCLES e seria extensão de método.
4. **Pergunta do artigo.** Com (b), a pergunta vira "a diversificação explica a ocupação além
   do sinal filogenético", que é a forma defensável. Com (a), o artigo pode no máximo afirmar
   sinal filogenético na persistência local.
5. O S2/S6 continua válido como estudo de poder sob o modelo correto, mas o caso de estudo
   precisa do nulo novo antes de qualquer teste.

### S8b. Nulos que preservam a ocupação (feito em 21/12/2026, `data-raw/s8b_nulls.R` e `.rds`)

**Desenho.** Pool do interior a 25 km (59 espécies), n = 7 comunidades. Dois nulos para a
razão de verossimilhança, comparados ao χ²:
- **perm:** permutação dos rótulos das espécies na árvore, que preserva a ocupação de cada
  espécie e apaga qualquer ligação com a filogenia;
- **boot:** bootstrap paramétrico de uma ocupação Beta(0,259; 0,418) com sinal filogenético
  dado pelo λ de Pagel estimado nos dados (escore normal da ocupação, `nlme::gls` com
  `corPagel`). O nulo mantém o sinal filogenético geral e apaga a ligação com DR ou regimes.

Validação: 100 réplicas por gerador, B = 49 reamostragens por nulo, testes DR em γ e regimes
do BAMM em γ. Geradores:
- `beta` (sem sinal);
- `beta_phylo` (browniano, λ = 1);
- `dr_effect`: ocupação latente com λ = 0,5 mais 0,7 DP × log DR terminal padronizado;
- `regime_effect`: o mesmo fundo mais 1 DP no regime focal do BAMM (regime 4, com 4 pontas,
  o maior regime não basal da amostra 1 do BAMM; outras amostras da posterior têm regimes
  maiores, ver S8c).

Aplicação: os 7 testes do S8 nos dados do interior, com B = 999. Tempo: 196 min de
validação e 85 min de aplicação, 0 erros.

**Taxa de rejeição a 5%** (IC de Wilson 95% entre parênteses só onde importa):

| gerador | teste | χ² | perm | boot |
|---|---|---|---|---|
| beta | DR em γ | 0,35 | 0,02 | 0,03 |
| beta_phylo | DR em γ | 0,40 | 0,05 | 0,07 (0,03–0,14) |
| dr_effect | DR em γ | 1,00 | **0,99** | **0,98** |
| regime_effect | DR em γ | 0,34 | 0,02 | 0,03 |
| beta | regimes em γ | 0,85 | 0,07 | 0,05 |
| beta_phylo | regimes em γ | 0,97 | 0,44 (0,35–0,54) | 0,05 |
| dr_effect | regimes em γ | 0,99 | 0,20 | 0,06 |
| regime_effect | regimes em γ | 0,99 | 0,37 | 0,08 (0,04–0,15) |

λ̂ médio nas réplicas: 0 (beta), 0,91 (beta_phylo), 0,24 (dr_effect), 0,46 (regime_effect).

- **O bootstrap filogenético tem tamanho correto** nos quatro geradores para os dois testes
  (0,03 a 0,08 sob ausência de efeito no termo testado).
- **A permutação só é válida sem sinal filogenético.** Sob `beta_phylo` o teste de regimes
  rejeita em 44% das réplicas, como previsto no S8: ela testa sinal filogenético, não efeito
  da diversificação. O teste de DR escapa porque o DR terminal quase não tem sinal
  filogenético nesta árvore.
- **Poder:** um efeito de DR de 0,7 DP é detectado em ~98% das réplicas pelos dois nulos. Um
  efeito de regime de 1 DP restrito a 4 pontas não é detectado (0,08 com boot, perto do
  tamanho). *Correção (S8c):* com B = 99 e 150 réplicas, o poder nesse cenário é 0,21
  (0,16–0,29). Aqui a regra p < 0,05 com B = 49 equivale a 4%, o que explica só parte da
  diferença; o resto pode ser acaso das 100 réplicas (não testado).

**Dados do interior (B = 999):**

| teste | LR | gl | p χ² | p perm | p boot |
|---|---|---|---|---|---|
| DR em γ | 2,85 | 1 | 0,091 | 0,41 | 0,44 |
| DR em μ | 2,96 | 1 | 0,085 | 0,43 | 0,44 |
| DR nos dois | 2,96 | 2 | 0,23 | 0,62 | 0,64 |
| λ do BAMM em γ | 1,75 | 1 | 0,19 | 0,56 | 0,58 |
| λ do BAMM em μ | 2,91 | 1 | 0,088 | 0,45 | 0,47 |
| regimes em γ | 29,99 | 4 | 4,9 × 10⁻⁶ | 0,20 | 0,23 |
| regimes nos dois | 30,52 | 8 | 1,7 × 10⁻⁴ | 0,25 | 0,28 |

O λ̂ da ocupação nos dados é 0, então os dois nulos coincidem na prática. Os quantis de 95%
do LR sob os nulos ficam entre 17 e 47, uma ordem de grandeza acima dos do χ².

**Consequências (interpretação minha):**
1. **Nenhuma covariável de ramo nem regime do BAMM explica a ocupação no interior** quando o
   nulo preserva a ocupação de cada espécie. O p < 10⁻⁵ dos regimes no S5 é inteiramente
   sobredispersão.
2. **A ocupação do interior não tem sinal filogenético detectável (λ̂ = 0).** Vai na mesma
   direção do λ ≈ 0 que Rocho et al. (2026, preprint) acharam para a contribuição de cada
   espécie ao turnover (C<sub>i</sub>, A<sub>i</sub>), embora a métrica seja outra. É um pool
   de 59 espécies e 7 áreas; não testei o poder do λ̂ nesse tamanho.
3. **O nulo padrão do caso de estudo passa a ser o bootstrap filogenético (b).** Ele tem
   tamanho correto com ou sem sinal e não custa poder frente à permutação quando o efeito é
   real. A permutação fica como checagem.
4. **Limite do poder.** O desenho detecta um efeito forte de DR, mas não um regime pequeno.
   O poder para efeitos menores de DR e para regimes maiores está no S8c.

### S8c. Poder do bootstrap filogenético (feito em 27–28/12/2026, `data-raw/s8c_power.R`, `s8c_check.R` e `.rds`)

**Pergunta.** Os testes nulos do S8b no interior são informativos, ou o desenho não teria
como detectar o efeito?

**Desenho.** Mesmos dados, árvore, gerador e LR do S8b (59 espécies, n = 7). Dois regimes
focais: 4 pontas (amostra 1 do BAMM, tamanhos 51/4/2/1/1) e 17 pontas (amostra 52,
34/17/4/2/2). Em 44% das 100 amostras do BAMM o regime focal tem ≥ 20% das pontas.

1. **Atalho (`s8c_power.R`):** uma reamostragem por réplica e valor crítico comum a todas as
   réplicas do cenário (*warp-speed bootstrap*, [CITAR: referência não verificada]). 30
   cenários × 500 réplicas, 0 erros.
2. **Bootstrap completo (`s8c_check.R`):** B = 99 por réplica, nos mesmos dados simulados,
   parando quando p ≤ 0,05 deixa de ser possível (a decisão é a mesma). 10 cenários de regime,
   100 a 150 réplicas, 0 erros.

**O atalho falhou para os regimes.** Uma das duas âncoras com o S8b não bateu (regime de 4
pontas, 1 DP: 0,23 contra 0,08), e o bootstrap completo mostrou que o atalho erra a decisão
em muitas réplicas e subestima o poder do regime de 17 pontas. O LR observado e o reamostrado
dependem do mesmo λ̂, e o quantil de 95% vai de ~45 (λ̂ < 0,1) a até ~135 (λ̂ > 0,6), então um
valor crítico comum não serve. **Os poderes de regime em `s8c_power.rds` não devem ser usados.**
Para DR o quantil é estável (16–20) e a âncora bate (0,996 contra 0,98). O DR não foi refeito
com o bootstrap completo desta etapa.

**DR em γ (atalho, 500 réplicas; IC de Wilson de até ±0,04):**

| efeito (DP) | λ de fundo 0 | λ de fundo 0,5 |
|---|---|---|
| 0 | 0,05 | 0,07 |
| 0,2 | 0,31 | 0,31 |
| 0,3 | 0,55 | 0,50 |
| 0,4 | 0,78 | 0,72 |
| 0,5 | 0,90 | 0,92 |
| 0,7 | 0,99 | 1,00 |

**Regimes em γ (bootstrap completo, λ de fundo 0, o estimado nos dados).** A diferença é a
da ocupação média entre o regime focal e o resto, nas simulações (500 réplicas):

| regime focal | efeito (DP) | diferença de ocupação | poder (IC de 95%) | atalho, mesmas réplicas |
|---|---|---|---|---|
| 17 pontas | 0 | 0,01 | 0,03 (0,01–0,08) | 0,04 |
| 17 pontas | 0,5 | 0,18 | 0,18 (0,12–0,27) | 0,20 |
| 17 pontas | 1 | 0,35 | 0,55 (0,47–0,62) | 0,28 |
| 17 pontas | 1,5 | 0,49 | 0,72 (0,63–0,80) | 0,46 |
| 17 pontas | 2 | 0,60 | 0,91 (0,84–0,95) | 0,58 |
| 4 pontas | 0 | 0,00 | 0,08 (0,04–0,15) | 0,06 |
| 4 pontas | 1 | 0,35 | 0,21 (0,14–0,30) | 0,26 |
| 4 pontas | 2 | 0,58 | 0,55 (0,45–0,64) | 0,44 |
| 4 pontas | 3 | 0,68 | 0,80 (0,71–0,87) | 0,85 |

Com λ de fundo 0,5, só o regime de 4 pontas com 1 DP foi refeito: 0,21 (0,16–0,29).

**Dados do interior com a configuração de 17 pontas (B = 999):** LR 37,3, 4 gl, p do χ² =
1,6 × 10⁻⁷, p do bootstrap = 0,106. Diferença de ocupação observada: 0,17 no regime de 17
pontas e −0,03 no de 4. Correlação observada entre DR e ocupação: −0,13.

**Consequências (interpretação minha):**
1. **DR:** o resultado nulo é informativo só para efeitos fortes. O poder chega a ~0,75 com
   0,4 DP e a ~0,9 com 0,5 DP; com 0,3 DP é ~0,5. O texto pode dizer "sem efeito forte de DR",
   não "sem efeito".
2. **Regimes:** o resultado nulo é evidência fraca. O teste só passa de 0,8 perto de 2 DP no
   regime de 17 pontas e de 3 DP no de 4. A diferença observada no regime de 17 pontas (0,17)
   é do tamanho da simulada com 0,5 DP, em que o poder é 0,18: um efeito real desse tamanho
   passaria despercebido em ~4 de 5 casos.
3. **O limite é o desenho** (59 espécies, 7 áreas), não o nulo: o bootstrap mantém o tamanho.
   Não testei quanto mais espécies ou áreas aumentariam o poder.
4. Só duas configurações de regimes foram testadas; no artigo o teste deve ser feito sobre a
   posterior do BAMM.

### S8d. ClaDS2: taxas e ocupação (feito em 28/12/2026, `data-raw/benicio2021_clads_tests.R`, `benicio2021_clads_posterior.R` e `.rds`)

**Pergunta.** As conclusões com DR e BAMM (S5 e S8b) mudam se a taxa de especiação por ramo vier
do ClaDS2?

**Rodada.** Árvore do Portik inteira (5326 pontas), f = 0,659, convergência em 1001 iterações
(Gelman 1,034). MAP: σ = 0,54, α = 0,67, ε = 0,007. Sem NA nos ramos dos três pools. A ordem dos
ramos foi conferida: Spearman de 0,94 entre a taxa do ramo terminal e a taxa da ponta, e de 0,92
entre ramo pai e filho.

**Concordância entre métodos (Spearman por ramo):**

| árvore | ramos | n | ClaDS2–DR | ClaDS2–BAMM | DR–BAMM |
|---|---|---|---|---|---|
| regional | todos | 442 | 0,28 | 0,51 | 0,26 |
| regional | terminais | 222 | 0,36 | 0,38 | 0,23 |
| regional | terminais, sem enxertadas | 198 | 0,48 | 0,38 | 0,30 |
| interior, 25 km | todos | 116 | 0,39 | 0,48 | 0,26 |
| interior, 25 km | terminais | 59 | 0,40 | 0,15 | 0,25 |

- No interior, o ClaDS2 é a covariável que mais varia: DP do log da taxa de 0,63, contra 0,35
  no DR e 0,18 no BAMM.

**Testes com a taxa MAP** (interior, 25 km, 59 espécies, 7 áreas; B = 999; as mesmas
reamostragens do S8b):

| taxa em | LR | gl | p χ² | p permutação | p bootstrap | quantil 95% do bootstrap |
|---|---|---|---|---|---|---|
| γ | 1,67 | 1 | 0,20 | 0,53 | 0,56 | 19,4 |
| μ | 2,58 | 1 | 0,11 | 0,47 | 0,47 | 19,8 |
| γ e μ | 2,62 | 2 | 0,27 | 0,61 | 0,65 | 26,6 |

**Testes com a verossimilhança integrada** (99 amostras do posterior, como o S3 recomenda;
bootstrap filogenético com B = 199, reajustando a integrada em cada reamostragem):

| taxa em | LR | β | p χ² | p bootstrap | mediana e quantil 95% do bootstrap |
|---|---|---|---|---|---|
| γ | 19,4 | −0,69 | 1 × 10⁻⁵ | 0,57 | 21,1; 47,1 |
| μ | 23,9 | 0,88 | 1 × 10⁻⁶ | 0,42 | 21,4; 46,0 |

- **O χ² da integrada não serve com ocupação sobredispersa:** no bootstrap, sem efeito, ele
  rejeita em 99,5% dos 398 ajustes.
- **Por quê:** a média das verossimilhanças é dominada pela amostra que melhor se ajusta. O
  número efetivo de amostras é ~1 (1,09 em γ e 1,01 em μ nos dados; mediana de 1,1 no
  bootstrap). Na prática, a integrada escolhe a melhor entre 99 covariáveis.
- **O posterior é pouco informativo no pool:** Spearman mediano de 0,63 entre amostras; o DP do
  log da taxa dentro de um ramo (0,56) é quase o DP entre ramos (0,66).
- O otimizador foi simplificado (dois pontos de partida) e conferido contra o completo: a mesma
  estatística nos dados e em duas reamostragens, em γ e em μ.

**Ocupação esperada contra observada** (999 simulações; taxa MAP em γ ou em μ):

| d (km) | ΔAIC do constante | variância da ocupação obs. (sim.) | Jaccard obs. (sim.) | união obs. (sim.) |
|---|---|---|---|---|
| 0 | 10,9 | 5,2 (1,4–3,1) | 0,59 (0,39–0,53) | 37 (36–37) |
| 25 | 0,6 | 7,6 (1,1–2,4) | 0,59 (0,20–0,29) | 37 (53–59) |
| 50 | 5,9 | 7,5 (1,3–2,5) | 0,59 (0,19–0,28) | 37 (55–62) |

- O padrão é o de DR e BAMM: a variância da ocupação e o Jaccard ficam fora do intervalo
  simulado nos três pools (p = 0,002). Também ficam fora os singletons (d = 0) e a união e as
  difundidas (d = 25 e 50).
- Com d = 0 e 50, o ClaDS2 melhora o AIC (β negativo em γ ou positivo em μ: menos ocupação onde
  a especiação é maior). Esses dois pools não foram testados contra o bootstrap; com d = 25, o
  quantil de 95% do LR nulo é ~19, acima dos LRs de ~13 (d = 0) e ~8 (d = 50).
- A taxa em γ e μ ao mesmo tempo não foi simulada: com d = 50, o piloto parou nela porque as
  taxas ajustadas não eram válidas para simular.

**Interpretação (minha):**
- A conclusão do caso de estudo não depende do método: DR, BAMM e ClaDS2 dão nulo contra o
  bootstrap filogenético.
- Pelo S8c, o nulo de uma covariável contínua exclui só efeitos fortes. Aquele poder foi
  calculado para o DR, não para o ClaDS2.
- A recomendação do S3 (integrada para o teste, com χ²) vale só quando o DAMOCLES descreve bem
  os dados. O S3 simulou o próprio DAMOCLES. Com ocupação sobredispersa, a integrada também
  precisa do bootstrap.

**Consequências:**
1. No artigo, relatar o ClaDS2 com MAP e integrada, as duas contra o bootstrap filogenético.
2. A documentação de `damocles_samples(integrate = TRUE)` recomenda a integrada para o teste e dá
   p de χ². Falta avisar que ele é liberal com ocupação sobredispersa (a decidir).

### 3.8 Extensões de código que o plano exige

1. Verossimilhança integrada sobre configurações (S3c): feito em 22/11/2026, `damocles_samples(integrate = TRUE)`.
2. Bootstrap em blocos de comunidades (S5), em `damocles_partition_test()` ou numa função
   de reamostragem.
3. Regime que depende da comunidade (costa e interior) nos ramos terminais (2.2a), se a
   opção (a) for escolhida.
4. Funções auxiliares de casamento de nomes e enxerto ficam em `data-raw/`, não no pacote.

## 4. Caso de estudo: ordem das análises

- **E1. Taxonomia e árvore do pool (feito em 2026-11-09):** `data-raw/benicio2021_trees.R`
  constrói as tabelas de 2.1 e 2.2 e uma árvore-mestre por árvore do Portik (melhor e 100
  bootstraps), com todos os enxertos; cada pool é podado dela. Idades da raiz: 115 Ma para
  112 e para o pool regional (bootstraps de 106 a 154) e 166 Ma para 248 (160 a 195). A
  distância RF normalizada à árvore de Benício é 0,19 para 112 e 0,20 para 248.
  - **Piloto de tempo** (melhor árvore, 14 comunidades, um núcleo): `damocles_fit(shared =
    TRUE)` leva 0,8 s com 112 espécies e 1,6 s com 248; com DR como covariável de γ, 2,4 s e
    3,3 s; um ajuste por comunidade, 10 s e 14 s. Com 6 núcleos, 1.000 réplicas de S1 com
    três modelos cada levam algo como 15–30 min por cenário, e os 100 bootstraps, poucos
    minutos. Com o pool regional (222), o ajuste constante leva 1,4 s. O custo não limita o
    plano com estes tamanhos; pools de milhares de espécies
    (E6) ainda precisam de piloto próprio.
- **E2. Regimes e taxas:**
  - BAMM do Vasquez-Restrepo: o zip tem o event data de cada uma das 100 corridas de
    anfíbios (conferido em 2026-11-09; baixado só o que é de anfíbios);
  - ClaDS próprio sobre o Portik podado (RPANDA, em `data-raw/`);
  - DR com `dr_rates()`;
  - mudança fenotípica por ramo com o `traittree` (Maitner et al. 2026; ver 4.1), com os
    traits do TetrapodTraits (212 das 222 espécies do pool), como covariável de ramo. A
    árvore do ajuste continua datada; só a covariável vem da árvore reescalada;
  - GeoSSE de Benício et al. (2021) como referência da diferença costa contra interior.

  **Andamento do E2 (20/12/2026).** Saídas em `data-raw/` não versionadas (presas à ordem de
  ramos das árvores do Portik, sem licença aberta), como as árvores do E1.
  - *DR e mudança fenotípica* (`data-raw/benicio2021_edge_covariates.R`, ~30 s): por ramo, na
    melhor árvore e nas 100 de bootstrap dos três pools. Traits: log CRC, log tamanho da prole
    e verticalidade; casam com o TetrapodTraits 211/222 (regional), 237/248 e 102/112, com
    sinônimos genéricos (Hypsiboas, Ololygon, Pithecopus, Eupemphix). O tamanho da prole falta
    em ~40% das espécies e vem da reconstrução. Ramos terminais das espécies sem traits (11 no
    regional) têm mudança zero; a covariável exige valores positivos, então decidir no E4 se
    esses ramos recebem o valor do ramo pai ou ficam de fora. O Rphylopars avisa de matriz
    quase singular em algumas árvores de bootstrap. Correlação de Spearman entre log DR e a taxa
    de mudança fenotípica por ramo: 0,12–0,22, ou seja, a covariável fenotípica traz informação
    distinta da taxa de diversificação.
  - *BAMM* (`data-raw/benicio2021_bamm.R`, 20 min em 6 núcleos): 10 amostras do posterior por
    árvore do Vasquez-Restrepo (1000 no total) e a melhor configuração de cada uma, levadas para
    a melhor árvore do Portik e para o bootstrap k (pareamento só por índice). Como as
    topologias diferem, cada ramo do pool recebe o valor do ramo do Vasquez acima do MRCA das
    suas espécies; espécies sem correspondente (11/222: linhagens não descritas e enxertadas)
    herdam o valor do ramo pai. Pool regional: mediana de 5 regimes por amostra (2–9); todas as
    100 melhores configurações têm mais de um regime (3–9). Spearman entre λ médio do BAMM e DR
    por ramo: 0,26.
  - *ClaDS2*: o RPANDA foi trocado pelo PANDA.jl, rodado sobre a árvore inteira do Portik (5326
    pontas), e não sobre o pool podado, porque o pool cobre Hyloidea e Microhylidae. Script em
    `data-raw/benicio2021_clads.jl`. O PANDA.jl 0.0.8 limita o RCall a 0.13, que falha com R
    4.6; roda num ambiente com cópia local do PANDA e limite do RCall relaxado para 0.14, sem
    mudar código. Piloto: ~6,9 s por iteração (3 cadeias), o que torna inviável rodar nas 100
    árvores de bootstrap; só a melhor árvore. Fração amostral f = 5326/8085 = 0,659 (8085
    espécies de Anura no AmphibiaWeb, consultado em 20/12/2026; o Amphibian Species of the
    World 6.2 dá 8075 na mesma data), única para a árvore toda. Agendado para a madrugada de
    27 para 28/12/2026 (LaunchAgent `com.comdynamite.clads`, 00:05, uma vez só, com
    `caffeinate`; ambiente em `~/.julia/environments/clads-r46`): checagem de Gelman a cada
    500 iterações, alvo 1,05, teto de 5000 (~10 h). Em seguida, `data-raw/benicio2021_clads.R`
    leva a taxa MAP de cada ramo aos ramos do pool pelo mesmo método do BAMM (198/222 espécies
    do regional estão no Portik; as 24 enxertadas herdam do ramo pai). Log em
    `data-raw/benicio2021_clads.log`. Rodada feita: convergiu em 1001 iterações (S8d).
- **E3. Ajuste base:** `damocles_fit(shared = TRUE)` com γ e μ constantes, pools de 248 e
  112, e `sympatry` livre e fixa em 0.
- **E4. Regimes e covariáveis:**
  - LRT e intervalos por perfil;
  - `damocles_samples()` sobre as configurações do posterior, com o estimador vencedor
    de S3;
  - `damocles_partition_test()` com a melhor configuração;
  - mudança fenotípica por ramo como `edge_covariate`, ao lado de DR e ClaDS: hipótese
    distinta, de que a evolução fenotípica, e não a taxa de diversificação, se associa à
    dinâmica local. Se os regimes derem nulo, este teste é a resposta ao argumento de que
    sinal fraco na árvore datada não exclui estrutura por traits (Maitner et al. 2026).
- **E5. Robustez:**
  - bootstrap em blocos (S5);
  - 100 árvores do Portik e 97 da Feng (S7);
  - pool de 112 contra 248;
  - com e sem as espécies enxertadas.
- **E6. Escala da Mata Atlântica (parte do artigo único):** o ATLANTIC AMPHIBIANS filtrado por esforço e por qualidade
  da coordenada, com ajustes por clado (famílias ou gêneros com pelo menos cerca de 20
  espécies) e regimes dentro de cada clado. Comparar com os modelos "global" e "por clado"
  de Reijenga et al. (2026).

### 4.1 Proxy de persistência (sugestão do Januário, 17–19/11/2026, `data-raw/persistence_proxy/`)

**Ideia.** Na foto única de Benício, τ = log(c + e) não é identificável; ε = logit(c/(c+e))
aproxima-se da ocupação. O Januário sugeriu usar um traço como proxy de persistência,
validá-lo onde há dinâmica temporal e então testá-lo contra as taxas de diversificação no
pool regional (ES-sim/FiSSE contra DR ou ClaDS, e covariável de traço no DAMOCLES).

**Etapa 1 — traços do TetrapodTraits no pool** (`tt_match.R`, `proxy_size_habitat.R`):
- TetrapodTraits v3.0.1 (Moura et al. 2024, doi 10.1371/journal.pbio.3002658) casa 212 de
  222 espécies do pool (nomes antigos: *Hypsiboas*, *T. venulosus*, *Eupemphix*); só
  valores observados (sem imputação).
- ES-sim de log CRC, verticalidade e amplitude de habitat contra log DR (melhor árvore do
  Portik + 100 bootstraps, 196 espécies): nulo (CRC r = 0,17, p = 0,12; ≤ 1% das árvores
  significativas). Ocupação (n de sítios no ATLANTIC AMPHIBIANS) contra DR: r = −0,08.
- PGLS da ocupação: cresce com CRC e com amplitude de habitat (esta em parte circular).
- Isso não diz se tamanho ou habitat medem persistência; o proxy nunca foi validado.

**Etapa 2 — longevidade** (`longevity_coverage.R`): a união de Stark & Meiri (2018, doi
10.1111/geb.12804), Stark et al. (2020, doi 10.1111/geb.13069) e TetrapodTraits dá 674
anfíbios, mas só 20 das 222 espécies do pool. Reinke et al. (2022, doi
10.1126/science.abm0151) não tem nenhuma espécie do pool. Traços demográficos da Mata
Atlântica praticamente não existem.

**Etapa 3 — validação no NAAMP** (USGS, doi 10.5066/F7G44NG0; protocolo unificado
2001–2015; unidade = ponto de escuta, estação = ano, réplica = visita):
- 40 espécies (sem complexos) com ≥ 50 pontos, 34 com longevidade.
- Modelo de ocupação dinâmica em Stan (algoritmo forward, efeitos aleatórios não
  centrados, priors explícitos). Versões: v2 (rota e ano em c e e; rota e ponto em p;
  janela fixa), v3 (+ observador em p, ponto em ψ, c e e), v4 (+ estado × janela e
  ano × janela em p, isto é, fenologia regional e interanual). c e e da espécie são
  integrados sobre a distribuição dos efeitos aleatórios (Monte Carlo); o valor da
  "unidade mediana" representa mal a espécie (ε mediano 5,6 contra integrado 2,4 em
  *P. crucifer*).
- **PPC:** o número de trocas entre anos é superestimado em todas as versões (os dados
  são mais persistentes que o modelo); a fenologia por estado reduz o desvio, mas não o
  elimina. A taxa de detecção na janela 2 vai de 0,12 (Mississippi) a 0,95 (Maine) em
  *P. crucifer*.
- **Robustez (10 espécies, `compare_versions.R`):** postos entre v2 e v4 — e 0,88, c 0,92,
  ε 0,78, τ 0,92. Correlação de e com a detectabilidade empírica: −0,62 (v2), −0,43 (v4).
- **Lote de 34 espécies** (`run_overnight.sh`, v4): 20 passam no filtro (≥ 10 rotas,
  R-hat < 1,05, < 5% de draws NaN). Falham, entre outras, *A. americanus* (R-hat 1,42
  mesmo com 2.000 iterações), *H. chrysoscelis*, *Gastrophryne* (c + e ≥ 1 em parte da
  posterior) e *A. terrestris*. O ajuste v4 de *P. crucifer* foi reconstruído do log
  (o `.rds` se perdeu); só resumos com 3 algarismos.
- Nas 20 espécies, e vai de 0,03 a 0,47 e c de 0,09 a 0,51; em geral e < c, mas não sempre
  (*P. ornata*), e τ não é dominado só por c. A medida direta de persistência é e
  (com estacionariedade, ε = log c − log e).

**Resultado (`pgls_persistence.R`, n = 20, λ por perfil em [0, 1], ≈ 0):**

| Modelo | log longevidade | logit detecção |
|---|---|---|
| log e ~ longevidade | −0,18 ± 0,35 (p = 0,60) | — |
| log e ~ longevidade + detecção | −0,07 ± 0,30 (p = 0,81) | −1,26 ± 0,47 (p = 0,016) |
| ε ~ longevidade + detecção | 0,29 ± 0,44 (p = 0,52) | 1,45 ± 0,68 (p = 0,048) |
| τ ~ longevidade + detecção | 0,14 ± 0,22 (p = 0,53) | −0,50 ± 0,33 (p = 0,15) |

- CRC também é nulo (β = 0,007, p = 0,98). Propagando a posterior de e (200 draws), a
  inclinação da longevidade tem mediana 0,00 (IC 90% −0,43 a 0,35). Com filtro frouxo
  (R-hat < 1,10, n = 26), o mesmo padrão.
- Poder: com EP ≈ 0,3, só seria detectável uma variação de cerca de 3× em e entre 4 e 16
  anos de longevidade.
- Índice de canto médio (1–3) como proxy de abundância local: sozinho, −0,61 ± 0,42
  (p = 0,16); com a detecção no modelo, some (−0,26, p = 0,52; n = 26: −0,03). Correlação
  com a detecção: 0,37.

**Leitura (interpretação).** Longevidade e tamanho não predizem persistência local no
NAAMP. O único preditor é a detectabilidade, com duas leituras não separáveis com estes
dados: (i) artefato, o modelo ainda confunde detecção baixa com turnover; (ii) abundância
como causa comum, porque populações grandes cantam mais e também se extinguem menos
localmente. O índice de canto é uma medida grosseira de abundância e não decide entre as
duas. Além disso, turnover em pontos de escuta ao longo de ~15 anos é tempo ecológico, não
persistência de linhagem; a ligação com a diversificação é premissa.

**Consequências.**
1. Não usar longevidade (nem tamanho) como proxy de τ no pool de Benício.
2. O ATLANTIC AMPHIBIANS tem abundância local; se a leitura (ii) valer, a abundância é o
   candidato a proxy de persistência no próprio pool. Antes, decidir como separar
   abundância de detectabilidade (p.ex., Royle–Nichols no NAAMP com o índice de canto) e
   como padronizar abundância entre estudos com esforço desigual.
3. Discutir com o Januário antes de investir mais (nota curta em pt-BR). Reunião feita
   antes de 20/12/2026, sem decisão: ele ficou de olhar os resultados do NAAMP e ainda não
   respondeu. A escolha da abundância como proxy espera esse retorno.

#### Literatura nova (lida em 20/12/2026)

- **Rocho, Kalusche & Kuczynski (2026, preprint no Authorea).** Aves aquáticas do Mar de
  Wadden (73 espécies, 7 ilhas, 1996–2020). Calculam o desequilíbrio entre colonizações e
  extinções locais, NICE = (C − E)/(C + E), com eventos estimados pelo OLE do `sExtinct`
  (sem modelo de detecção), e a contribuição de cada espécie por jackknife: C<sub>i</sub>
  com sinal (tendência) e A<sub>i</sub> em módulo (peso no turnover). λ de Pagel ≈ 0 para
  as duas, em 100 árvores. O PC1 de história de vida (massa, incubação, tempo até o voo)
  reduz C<sub>i</sub> (β = −0,0023 ± 0,0009, p = 0,021, R² = 0,13): espécies lentas puxam
  para extinções. A amplitude de dieta reduz A<sub>i</sub> (p = 0,032); a história de vida
  não prediz A<sub>i</sub>. Testes univariados, exploratórios; os autores citam a densidade
  populacional como o fator que faltou.
- **Maitner et al. (2026, preprint no bioRxiv).** A falha da filogenia como proxy de traits
  vem das unidades dos ramos, não da topologia. Reescalam cada ramo pela mudança fenotípica
  reconstruída (browniano multivariado, Rphylopars; pacote `traittree`). Em simulação, a
  árvore reescalada é o melhor proxy em ~2/3 dos cenários e a datada em menos de 4%; em
  aves e mamíferos, surrogacy de 0,89–0,99 contra ~0–0,6. Com um só trait, a árvore
  reescalada prediz a unicidade funcional melhor que o próprio trait. Não trata de
  demografia; o único elo é Lavergne et al. (2013), citado por eles e ainda não lido.

**Consequências (interpretação minha).**

4. **Separar tendência de turnover.** O análogo da nossa persistência (e, τ) é o
   A<sub>i</sub> do Rocho, não o NICE nem o C<sub>i</sub>, que medem saldo direcional. Lá,
   a história de vida prediz o saldo, mas não o turnover, o que é coerente com o nulo da
   longevidade contra e no NAAMP. No texto: traits de vida dizem para onde a comunidade vai,
   não quanto ela se renova.
5. **A abundância fica como o candidato principal** (o Rocho aponta a densidade como o
   fator ausente), ainda condicionada ao retorno do Januário.
6. **Teste opcional e barato no NAAMP:** amplitude de habitat (TetrapodTraits) contra e,
   análogo ao preditor de A<sub>i</sub> no Rocho. Dieta de anuros tem pouca cobertura.
7. **Ler Lavergne et al. (2013)** antes de citar o elo entre ramos reescalados e tendências
   populacionais (precisa do PDF).

## 5. Cronograma (estimativa)

| Etapa | Duração |
|---|---|
| E1 (taxonomia e árvore) + piloto de tempo de computação | 1 semana |
| S1, S2, S6 (em paralelo, em background; S4 fechado com o S1) | 3–5 semanas |
| S3 + código da verossimilhança integrada + S5 e bootstrap em blocos | 2–3 semanas |
| E2–E5 (caso de estudo) | 2–3 semanas |
| E6 (escala da Mata Atlântica, com piloto de tempo para pools grandes) | 3–5 semanas |
| Redação do artigo único | 6–8 semanas |

## 6. Decisões

Tomadas em 2026-11-09:

1. Artigo único para a AmNat.
2. O pool de 248 é amostragem filogenética (sequências no GenBank), não pool regional.
3. Baixar a parte de anfíbios do Figshare, depois de conferir o conteúdo.
4. Contatar Etienne e Pigot só quando houver resultado concreto.

5. Pool regional: Mata Atlântica da Serra do Mar e do interior, com o Cerrado (2.2).
6. *Ischnocnema guentheri* C1, C3 e C4 como *Ischnocnema* sp1–sp3 (2.1).

Pendentes: nenhuma no momento.

## 7. Riscos

- **Poder com n = 14 pode ser baixo** (S2). Com o artigo único, a inferência já se apoia
  também no ATLANTIC AMPHIBIANS (E6), e Benício entra como o caso de amostragem padronizada.
- **Super-árvores com espécies imputadas** (Vasquez-Restrepo) distorcem taxas perto das
  pontas. Mitigação: comparar com o Portik, que é molecular.
- **Confusão entre barreira biogeográfica e dinâmica local** quando costa e interior
  compartilham o pool (2.2).
- **Esforço heterogêneo no ATLANTIC AMPHIBIANS:** ausências falsas inflam μ. A seleção de
  estudos do próprio conjunto (só inventários de comunidades, com composição e coordenadas)
  reduz o problema (2.2), mas não fixa esforço mínimo. Pode exigir
  um modelo de detecção. Com E6 dentro do artigo único, esse risco fica central: filtrar
  sítios por esforço e simular o efeito de detecção imperfeita sobre γ e μ (variante de S6).
  Exemplo para os Métodos: Rocho et al. (2026) estimam colonizações e extinções locais sem
  modelo de detecção; o S6b mostra que a falsa ausência vira extinção local.
- **Regimes por clado podem explicar pouco da dinâmica local.** Rocho et al. (2026) não
  acham sinal filogenético (λ ≈ 0) na contribuição de 73 espécies de aves ao turnover
  local. Mitigação: o S2 mostra poder alto para γ, e a covariável fenotípica por ramo (E4)
  cobre o caso em que a estrutura está nos traits e não nos clados.

## Referências (verificadas no Crossref, OpenAlex ou servidor de preprints em 2026-11-09)

Acrescentadas em 2026-12-20 (lidas no PDF; metadados do Maitner conferidos na API do
bioRxiv):

- Maitner, B. S., Pearse, W. D., Roehrdanz, P. R., Román-Palacios, C., Violle, C., &
  Enquist, B. J. (2026). Phylogenies capture functional diversity when branch lengths
  measure phenotypic change. *bioRxiv* (preprint). doi:10.64898/2026.12.08.772359
- Rocho, M., Kalusche, J. B., & Kuczynski, L. (2026). Functional traits rather than
  phylogeny shape species' contributions to the colonisation-extinction imbalance in
  Wadden Sea birds. *Authorea* (preprint). doi:10.22541/authorea.15007586/v1
- Lavergne, S., Evans, M. E. K., Burfield, I. J., Jiguet, F., & Thuiller, W. (2013). Are
  species' responses to global change predicted by past niche evolution? *Philosophical
  Transactions of the Royal Society B*, 368, 20120091. (Citado por Maitner et al.; não lido
  nem conferido no Crossref.)

Anteriores:

- Benício, R., Provete, D. B., Lyra, M., Heino, J., Haddad, C. F. B., Rossa-Feres, D. C., &
  da Silva, F. R. (2021). Differential speciation rates, colonization time and niche
  conservatism affect community assembly across adjacent biogeographical regions.
  *Journal of Biogeography*, 48, 2211–2225. doi:10.1111/jbi.14145
- Pigot, A. L., & Etienne, R. S. (2015). A new dynamic null model for phylogenetic
  community structure. *Ecology Letters*, 18, 153–163. doi:10.1111/ele.12395
- Portik, D. M., Streicher, J. W., Blackburn, D. C., Moen, D. S., et al. (2023). Redefining
  possible: combining phylogenomic and supersparse data in frogs. *Molecular Biology and
  Evolution*, 40, msad109. doi:10.1093/molbev/msad109
- Reijenga, B. R., Etienne, R. S., Murrell, D. J., & Pigot, A. L. (2026). Speciation
  history shapes patterns of assemblage species richness in birds. *Ecology Letters*, 29,
  e70432. doi:10.1111/ele.70432
- Vancine, M. H., Duarte, K. S., de Souza, Y. S., et al. (2018). ATLANTIC AMPHIBIANS: a
  data set of amphibian communities from the Atlantic Forests of South America. *Ecology*,
  99, 1692. doi:10.1002/ecy.2392
- Vasquez-Restrepo, J. D. (2024). A dataset containing speciation rates, uncertainty, and
  presence-absence matrices for more than 34,000 vertebrate species. bioRxiv (preprint,
  sem revisão por pares). doi:10.1101/2024.04.09.588748
- Para o restante do contexto metodológico (STRAPP, ES-sim, Title & Rabosky 2019, ClaDS,
  BAMM), ver a documentação de `damocles_samples()` e `dr_rates()`.
