# Diluição genética: a diversidade dos imigrantes reduz a carga migratória?

Escrito em 2027-01-01, depois de um piloto com sementes próprias (8 réplicas) e **antes da rodada completa**.
Scripts: `data-raw/genetic_dilution.R` e `data-raw/genetic_dilution_analysis.R`.

## Pergunta

No piloto de `dev/criterios-mecanismo-monopolizacao.md`, o mesmo número de imigrantes, dividido entre mais espécies,
deixou os residentes mais adaptados. Por quê, e quando vale o contrário?

Precedentes: a competição pode compensar a carga migratória (Alzate et al. 2017, doi:10.1111/jeb.13123), ou aumentá-la,
por reduzir a população residente (Case & Taper 2000, doi:10.1086/303351, só o resumo lido; Yamaguchi et al. 2021,
doi:10.1098/rspb.2021.0255). Não achei trabalho que fixe o total de imigrantes e varie o número de espécies.

## Explicação testada

O fluxo gênico só ocorre dentro da espécie. A carga de cada uma depende de m = I / N, os seus imigrantes por passo sobre os
seus residentes. Com o total fixo, mais espécies reduzem I. Se todas dividissem o sítio por igual, N cairia junto e m não
mudaria. O ganho exige **dominância**: uma espécie fica com quase todo o N e só uma fração do I.

Mede-se a **defasagem**: distância entre o ótimo médio da população e o ambiente, dividida pela distância da fonte.
0 é adaptada, 1 é igual à fonte.

## Desenho

Ilhas com fontes próprias, todas à mesma distância ambiental (15), h2 = 0,3, 1000 passos, competição entre espécies de
1, 0,8 e 0,5. 224 réplicas. Três conjuntos:

- **curva**: uma espécie, 0,1 a 31 imigrantes por passo. É a referência, defasagem em função de m;
- **divisão**: espécie focal já estabelecida, com 0,4, 1,6 ou 6,4 imigrantes; as outras trazem 25,6 ao todo, em 1, 3 ou 15
  espécies, ou nada;
- **oferta**: 1 a 16 espécies, sem vantagem inicial, com o total fixo (6,4 ou 25,6) ou com o número por espécie fixo (1,6 ou
  6,4).

## Hipóteses e regras de decisão

Dominante é a espécie mais abundante da ilha. IC 95% entre réplicas.

- **D1, só m importa.** A curva de uma espécie prevê a defasagem das populações em ilhas com várias, sem ajuste: R2 de 0,9 ou
  mais e viés de até 0,05, em cada nível de competição, sobre as médias por tratamento. Usa populações de 20 ou mais
  indivíduos e m dentro da curva; o número das que ficam de fora é relatado. **Sim** só se vale nos três níveis.
- **D2, diluição.** Com total de 25,6, a defasagem da dominante cai de 1 para 16 espécies (IC abaixo de zero), com competição 1.
- **D3, o contrário.** Com 6,4 por espécie, a defasagem da dominante sobe de 1 para 16 espécies (IC acima de zero), com
  competição 1. D2 e D3 juntas: o sinal depende do que se mantém fixo.
- **D4, dominância.** Com total de 25,6 e 16 espécies, a dominante fica abaixo, e as outras acima, da defasagem que a curva
  prevê para uma divisão por igual (m = imigrantes totais / residentes totais). Competição 1.
- **D5, a diversidade das outras não age por si.** Para a focal com 0,4 imigrante, passar as outras de 1 para 15
  espécies muda a defasagem em menos de 0,05 (IC inteiro dentro de ±0,05), com competição 1 e 0,8.

**Veredito:** "diluição com dominância" exige D1, D2 e D4. Sem D1, outra causa age além do fluxo gênico.

## O que o piloto mostrou

D1 a D4 no sentido esperado. R2 de 0,99 em D1, com 881 de 4198 populações: as outras são
pequenas ou recebem imigrantes demais para a curva. D3 vem de Yamaguchi et al. D5 foi restringida a 0,4 imigrante depois do
piloto: com 6,4, a focal perde a dominância para espécies que recebem menos imigrantes, e a defasagem dela sobe. Isso
passa por N, e D1 o cobre. O contraste com 6,4 é relatado sem critério.

## Limites previstos

D1 é quase uma consequência das premissas: G constante e competição que não depende do trait. Ela confirma que nada mais age
**no modelo**, não na natureza. A explicação de Alzate et al. (a competição seleciona contra imigrantes) não pode surgir aqui,
porque a competição não distingue genótipos. Populações pequenas são quase só imigrantes recentes.

## Resultado (2027-01-01)

D1 a D5, sim. Números e limites em `ROADMAP.md`, 2zzzy, e em `dev/analise-mecanismo-monopolizacao.qmd`.

**Correção (2027-01-01):** os imigrantes por passo são 11% mais que os rótulos (6,4 é 7,1). Os emigrantes foram calculados pelo
tamanho das fontes depois da dispersão, mas saem antes dela. Vale igual para a curva de referência e para os tratamentos, e
D1 a D5 não mudam. Teoria em `dev/teoria-diluicao-genetica.qmd`, no commit a050c7fa (depois disso, no repositório `genetic-dilution`).
