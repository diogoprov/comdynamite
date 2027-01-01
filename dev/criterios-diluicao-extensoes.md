# Extensões da teoria da diluição genética: desenho e critérios

Fixados em 2027-01-01, depois dos pilotos e antes da rodada. A teoria está em
`dev/teoria-diluicao-genetica.qmd`, seção "O que falta". Scripts:
`data-raw/genetic_dilution_extensions.R` (rodada) e
`data-raw/genetic_dilution_extensions_analysis.R` (análise). Os dados são todos simulados.

## Modelo

Os parâmetros são os da teoria: G = 6, V_E = 14, sigma = 10, r_max = 5, competição intraespecífica
0.01, emigração 0.1. Fluxo total de imigrantes: 7.1 por passo (baixo) ou 28.4 (alto). São os valores
reais, já corrigidos do erro de rótulo registrado em 2zzzz.

Três motores:

- **população**: recursão de N e da média do trait, com ou sem deriva (Poisson e binomial em N,
  amostragem da média com variância G/N);
- **indivíduos**: modelo infinitesimal sexual, com G livre. A competição age sobre o fenótipo de
  cada indivíduo;
- **pacote**: `simulate_metacommunity()` com `mutation_var`.

A competição dependente do trait é a · exp(−Δ²/2w²), em que Δ é a diferença entre as médias das
espécies e w a largura (w = Inf: não depende do trait). Ela também seleciona: afasta a média das
médias dos competidores.

## Partes e critérios

**E1. Limiar da dominância com competição dependente do trait** (2 espécies, fluxo baixo, D de 1 a
15, w = Inf, 20, 14, 11, 9; 224 réplicas). A divisão igual é instável quando
D²x(1−x)/V > m + (1−m)·G·(1/V − (L−1)/(L·w²)). A previsão é que o limiar caia quando w diminui.
Cumprido se:

- o D em que a parcela da mais abundante cruza 0.75 cresce com w, na ordem dos cinco valores, e os
  IC de 95% de w = 9 e w = Inf não se sobrepõem;
- a partir de 2 unidades acima do limiar previsto, o maior desvio absoluto entre simulação e
  recursão determinística é ≤ 0.03, na parcela e no lag.

**E2. Total de imigrantes fixo** (1 a 16 espécies, D = 15, fluxo alto). Com w = 20 e w = 10, o lag da
dominante é menor com 16 espécies do que com 1 (IC de 95% todo abaixo de 0), nos motores de população
e de indivíduos. No de população, R² ≥ 0.95 contra a recursão.

**E3. Imigrantes por espécie fixos** (mesmo desenho, fluxo baixo por espécie). De 1 para 8 espécies, o
lag da dominante sobe com w = Inf e cai com w = 10 (IC de 95% sem incluir 0), nos dois motores. É a
inversão de sinal. O resultado com 16 espécies e com w = 20 é descrito, sem critério.

**E4. Coexistência de espécies adaptadas com competição < 1** (4, 8 e 16 espécies; competição 0.5 e
0.8; fluxos baixo e alto; início vazio; 224 réplicas). Cumprido se, em todas as células, ≥ 90% das
réplicas terminam com um número de espécies adaptadas que a recursão dá como estável, e se
R² ≥ 0.95 entre o lag simulado e o previsto para esse número (combinações com ≥ 10 réplicas).

**E5. Deriva ecológica em torno do limiar** (2 espécies, 8 distâncias, 224 réplicas). A cadeia de
Markov da parcela, sem parâmetro ajustado, erra no máximo 0.03 na parcela da mais abundante e no lag.
O lag em D = 0 fica fora, porque ali o trait não tem efeito.

**E6. Mutação e deriva em G** (motor do pacote, 1 a 16 espécies, fluxo total baixo fixo, 32 rodadas).
Abaixo do limiar (D = 3), a mudança do lag médio da ilha de 1 para 16 espécies é maior com G dinâmico
do que com G constante (IC de 95% todo acima de 0). Acima (D = 15), a dominante continua mais adaptada
com 16 espécies (IC de 95% todo abaixo de 0).

## O que já se sabia ao fixar os critérios

- Os critérios saíram dos pilotos (1/8 das réplicas, outras sementes: 15.5e6 contra 15e6). A rodada
  confirma o que o piloto mostrou. Não é um teste às cegas.
- O primeiro piloto tinha um erro: o deslocamento por competição calculado para a primeira espécie era
  aplicado a todas. A ordem dos limiares em E1 saía invertida, e isso revelou o erro. Foi corrigido, e
  o piloto repetido.
- O critério de ajuste de E1 era R² ≥ 0.95 a partir de 1 unidade acima do limiar. No piloto corrigido,
  deu 0.960 (parcela) e 0.755 (lag). Mudei para o desvio absoluto a partir de 2 unidades por dois
  motivos: o lag quase não varia nessa faixa, e perto do limiar a deriva suaviza a transição, o que
  a recursão determinística não representa (é o assunto de E5).
- Com imigrantes por espécie fixos, a recursão do motor de população tem dois estados estáveis perto do
  colapso, e o resultado depende do início. Por isso E3 não exige ajuste à recursão.
