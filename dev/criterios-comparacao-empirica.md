# Comparação empírica do pacote A, pergunta 7: critérios

Escrito em 2026-12-30, depois das simulações do pacote A (ROADMAP, 2zzzu) e **antes de abrir
qualquer valor de trait, ambiente ou abundância**. Complementa `plano-pacote-monopolizacao.md`. A
pergunta 16 (Milesi & Melo, Green et al.) fica para um documento próprio, depois da resposta dos
autores sobre a licença.

## Pergunta

Os dados de uma metacomunidade real são mais compatíveis com adaptação local dos residentes ou com
os rivais sem evolução, sobretudo a plasticidade? Não se pergunta se houve monopolização: o
classificador reconhece evolução, e M só pode ser previsto depois, dentro do modelo.

## O que já sabemos dos dados

- **Lido até agora:** nomes de coluna, contagens e valores ausentes; em Brans, também quantas células
  são maiores que zero.
- **Já publicado, e portanto não cego:**
  - Brans et al. (2017, doi:10.1098/rstb.2016.0030, resumo): o tamanho nas comunidades cai com a
    urbanização, com o oposto nas dominadas por espécies grandes; o tamanho genotípico de
    *Daphnia magna* é menor em populações urbanas; e a mudança nas comunidades foi "mainly driven by
    non-genetic intraspecific trait change".
  - Abrego et al. (2025, doi:10.1002/ecy.70174, resumo): método e associações entre traits e abundância.
    O resumo não separa genética de plasticidade.

Isso define os papéis:

| Dados | Papel | Trait |
|---|---|---|
| Cladóceros, Brans et al. | **teste do método**, com resposta conhecida de fora: predomínio de plasticidade nas comunidades | tamanho do corpo |
| Tundra, Abrego et al. | **caso novo** | SLA (principal); altura mediana (secundário) |

## Simulações com o desenho dos dados

Mesmo motor (`mono_engine.R`), paisagem implícita, 1000 passos. Seis modelos: os cinco da pergunta 7
e **evolução com plasticidade**, porque na natureza as duas ocorrem juntas. "Evolução" (E) é a soma
dos dois modelos com herdabilidade. Metade das simulações é de E, para que a probabilidade a priori
seja 0,5: 1500 por modelo sem evolução e 3000 por modelo com evolução, 12000 por conjunto de dados.

| Parâmetro | Prior | Por quê |
|---|---|---|
| h² | U(0,1; 0,6) em E, senão 0 | como na pergunta 7 |
| plasticidade | U(0,1; 0,6) só plástico; U(-0,4; 0,6) com evolução | valores negativos permitem que genética e plasticidade tenham sinais opostos, como o resumo de Brans sugere para *D. magna* |
| dispersão | log-uniforme, 0,001 a 0,1 | como na pergunta 7 |
| largura de nicho | U(7; 15); largos U(40; 80) | como na pergunta 7 |
| amplitude do ambiente | U(40; 100) | como na pergunta 7 |
| competição entre / dentro | U(0,5; 1); prioridade U(1,1; 1,5) | abaixo de 1 é preciso para a riqueza local observada |
| pool inicial | U(1; 2) x número de espécies observado | as extintas não aparecem nos dados |
| correlação do trait medido com o trait adaptativo | U(0,3; 1) | SLA e tamanho **não são** o ótimo ambiental |
| correlação do gradiente medido com o ambiente real | U(0,5; 1) | o eixo medido é um substituto |

Amostragem imitada:

| | Brans | Tundra |
|---|---|---|
| sítios | 83 (sai `PL4_GRE`, sem cladóceros) | 325 |
| espécies analisadas | todas as com ocorrência | as com SLA em 10 ou mais parcelas (57, contando uma vez as linhas repetidas) |
| indivíduos contados por sítio | U(100; 1000), não informado | abundância é cobertura: usar proporções |
| indivíduos medidos por população | U(5; 30), não informado | 3 |
| populações com trait | todas as presentes | mesma fração observada (0,57) |

Um teste de custo, só com simulações, deu 1 a 2 s (84 sítios, 27 espécies) e 4 a 8 s (325 sítios,
58 espécies) por rodada, e riqueza local média de 3 a 14 e de 4 a 24 espécies, conforme competição
e dispersão. As médias observadas são 4 e 11,3 (na tundra, só com as
espécies analisadas).

## Medidas

Só as que não dependem da unidade do trait nem do sentido do eixo. O gradiente é o primeiro eixo de
uma PCA das variáveis padronizadas: os sete raios de urbanização em Brans; elevação, radiação,
duração da neve, umidade e as quatro variáveis de temperatura na tundra. O NDVI fica fora, porque é
medida da própria vegetação. Trait em logaritmo.

1. Composição: riqueza local / total; dissimilaridade média entre sítios; ocupação média e seu desvio;
   equabilidade; dominância.
2. Composição e ambiente: R² ajustado do gradiente (linear e quadrático); largura média e dispersão dos
   centros de nicho, divididas pelo desvio do gradiente.
3. Trait: parte da variância dentro das espécies; correlação trait-gradiente dentro das espécies
   (módulo); correlação entre trait médio e centro de nicho das espécies (módulo); produto das duas
   com sinal (dentro e entre espécies vão no mesmo sentido?); desvio, entre espécies, da correlação
   trait-gradiente nas que têm 5 ou mais populações.

São 14 medidas. Em Brans falta o número de indivíduos medidos; por isso a parte da variância
dentro das espécies é a medida menos confiável, e a análise é repetida sem ela.

## Ordem e portões

Cada portão é lido antes do seguinte. Se um falhar, o que vem depois não é aberto ou não é interpretado.

**P1. Poder, só com simulações.** Random forest em 70% das simulações, avaliado em 30%, com a
amostragem de cada conjunto de dados.

| AUC de E contra plasticidade | Consequência |
|---|---|
| >= 0,80 | segue |
| 0,65 a 0,80 | segue, mas o veredito máximo é "indício" |
| < 0,65 | os dados não respondem à pergunta; os traits não são abertos |

**P2. Calibração, só com simulações.** Entre as simulações de teste com P(E) >= 0,90, pelo menos 85%
são de E; entre as com P(E) <= 0,10, no máximo 15%. Se falhar, recalibrar uma vez (regressão isotônica
em metade do teste) e conferir na outra metade.

**P3. Ajuste da composição.** Abrir só abundância e ambiente. A distância de Mahalanobis das medidas dos
grupos 1 e 2 aos dados tem de ficar abaixo do percentil 99 das simulações de pelo menos um modelo. Se
falhar, é permitida **uma** revisão dos priors de competição, dispersão, nicho e amplitude, registrada
antes de repetir P1 a P3. Se falhar de novo: "nenhum modelo reproduz os dados", e os traits não são
abertos.

**P4. Ajuste com os traits.** Mesma regra com as 14 medidas, sem direito a revisão. Se nenhum modelo
passa, não há veredito. Se passa, mas 3 ou mais medidas caem fora dos 95% centrais do modelo mais
provável, o veredito vem com a ressalva e as medidas são nomeadas.

## Vereditos

Dois números: P(E) do classificador com os seis modelos, e P(E | E ou plástico), de um classificador
treinado só com E e plasticidade em partes iguais. O segundo evita que a plasticidade perca só por ser
um modelo entre quatro.

| Resultado | Veredito |
|---|---|
| os dois >= 0,90 | compatível com evolução, e não só com plasticidade |
| P(E) >= 0,90 e o segundo entre 0,10 e 0,90 | variação intraespecífica adaptativa, origem não resolvida |
| segundo <= 0,10 | mais compatível com plasticidade |
| P(E) <= 0,10, com um rival sem variação intraespecífica à frente | sem sinal de evolução nem de plasticidade |
| outro | não resolvido |

**Brans, teste do método.** Previsão: o segundo número **não** chega a 0,90.

- Fica abaixo de 0,90: concorda com a evidência independente. Se ficar entre 0,10 e 0,90, a
  concordância é fraca, porque não resolver não é acertar.
- Chega a 0,90: discorda dela. Então o veredito da tundra não separa evolução de plasticidade, qualquer
  que seja o número, e isso é o resultado. A ressalva é que *D. magna* evoluiu de fato; mas é uma
  espécie em 27.

**Tundra.** Sem previsão de direção. O nosso palpite, que não conta como critério, é "origem não
resolvida".

**M previsto.** Só se o veredito for a favor de evolução e o R² de teste de M, com essa amostragem, for
>= 0,5. Relatado com intervalo de 90%, cuja cobertura no teste tem de ficar entre 85% e 95%.

## Controles e robustez

- **Permutação:** embaralhar o trait entre os sítios, dentro de cada espécie, 200 vezes. Um veredito
  a favor de evolução ou de variação adaptativa exige que o P(E) observado passe do percentil 95 das
  permutações.
- **Robustez:** repetir sem a variância dentro das espécies; com cada variável ambiental no lugar do eixo
  da PCA; na tundra, com altura e em cada uma das duas regiões
  grandes (Saana, 229 parcelas, e Malla, 79; Ailakka tem só 17); em Brans, só com espécies em 5 ou mais
  poças. O veredito é "robusto" se vale em 75% ou mais das repetições; senão, "sensível", dizendo a quê.
  Nenhuma repetição substitui o resultado principal.

## Limpeza dos dados, decidida agora

- **Brans:** 0 na tabela de tamanho vira NA. As 2 populações com frequência e sem tamanho entram só na
  composição; as 2 com tamanho e sem frequência ficam fora.
- **Tundra:** linhas repetidas de espécie e parcela (116): se idênticas, fica uma; se não, a cobertura é
  somada e o trait é a média ponderada pelo número de indivíduos. NA de trait continua NA.
- Nenhum valor extremo é retirado; valores impossíveis (negativos ou zero em trait) viram NA e são
  contados.

## O que não se conclui

- **Compatível não é demonstrado.** Só jardim comum ou transplante separa genética de plasticidade.
- O trait medido pode não ser o que a seleção vê; o prior de correlação reconhece isso, não resolve.
- As poças de Brans vêm em grupos de três por parcela e a tundra tem três regiões; a paisagem implícita
  ignora esse arranjo.
- Um só gradiente. Se a montagem depende de dois eixos independentes, P3 deve acusar.
- Plantas da tundra são clonais e longevas; 1000 passos com gerações sobrepostas não descrevem a
  demografia delas.

## Execução

1. Script das simulações e piloto de 50 por modelo, com sementes próprias: só custo e medidas ausentes.
2. Rodada completa. Estimativa: até 2 h com 16 núcleos; se o piloto indicar mais, AWS.
3. P1 e P2, commitados. Depois P3, commitado. Depois P4 e vereditos, Brans antes da tundra.

Qualquer mudança depois deste commit entra como emenda datada, com o que já se tinha lido.

## Emendas de 2026-12-30, antes da rodada completa

Aprovado pelo usuário no mesmo dia. Feitas depois de um piloto de 16 rodadas por modelo (32 nos dois com
evolução), em que se leram custo, medidas ausentes, riqueza e M. Nenhum dado foi aberto.

1. **São 13 medidas, não 14.** A ocupação média é idêntica à riqueza local dividida pelo total de
   espécies; ficou só uma.
2. **Ruído do trait medido.** A parte que não vem do trait adaptativo tem de se dividir entre e dentro
   das espécies: a fração dentro é sorteada de U(0; 0,5). O texto acima não dizia isso.
3. **M quase não existe neste desenho.** No piloto, M médio foi de até 0,04 em todos os modelos: com 27
   a 114 espécies no pool e competição entre espécies menor que dentro delas, raramente um sítio se
   fecha. Um veredito a favor de evolução nestes dados **não** será, portanto, indício de monopolização.
   A previsão de M segue a regra já fixada (R² >= 0,5), e o provável é que não seja feita.

Scripts: `data-raw/mono_empirical_stats.R` (as medidas, a mesma função para simulações e dados) e
`data-raw/mono_empirical_run.R`. Custo estimado: 1,9 h com 16 núcleos.

## Emenda 4, de 2026-12-30, depois de P1 e P2 de Brans e antes de abrir os dados

Aprovada pelo usuário. Motivo: em Brans o AUC contra plasticidade é 0,95 só com composição e gradiente e
0,77 só com o trait. O que separa os modelos é sobretudo a dominância, menor com evolução. Isso pode vir
de uma simplificação, a plasticidade igual em todas as espécies, e a dominância real depende de
processos fora do modelo.

1. **Plasticidade diferente entre espécies.** 500 comunidades plásticas em cada desenho, com b médio de
   U(0,1; 0,6) e o b de cada espécie de U(0; 2 x b médio), no máximo 1. São classificadas pelos
   classificadores já treinados. Se mais de 5% receberem o veredito "evolução" (os dois números
   >= 0,90), simular outras 1500, incluí-las no treino como plasticidade e repetir P1 e P2.
2. **Veredito só com o trait.** Um terceiro número, P(E | E ou plástico) de um classificador com as cinco
   medidas do trait. O veredito a favor de evolução exige que ele passe de 0,5; senão, vira "variação
   intraespecífica adaptativa, origem não resolvida", com a nota de que o apoio vem só da composição.

Vale para os dois conjuntos de dados. Script: `data-raw/mono_empirical_stress.R`.

## Emenda 5, de 2026-12-30, depois de P1 a P3 da tundra e antes de abrir o SLA

São **58 espécies** na tundra, não 57. A regra (SLA em 10 ou mais parcelas) não mudou. O 57 veio de uma
contagem que usava só a primeira de cada par de linhas repetidas; com a fusão que a seção de limpeza já
mandava fazer, *Trichophorum cespitosum* passa de 9 para 10 parcelas. As simulações usaram 57, diferença
sem importância prática. O resultado principal é com 58; ele é repetido sem essa espécie, à parte da conta
dos 75% de robustez, e se o veredito mudar isso é dito junto dele.

Lido até aqui: composição, ambiente e em quais linhas falta SLA. Nenhum valor de SLA ou altura.
