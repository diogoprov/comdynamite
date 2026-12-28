# Estratégia para achar bugs antes da 1.0.0 no CRAN

Escrita em 2026-12-28. Janela: até a reabertura do CRAN (submissões fechadas de 2026-12-22 a
2027-01-07). A API está congelada (`tests/testthat/test-api.R`): só entram correções.

## De onde vêm os bugs deste pacote

A cobertura de linhas é de 99,8%, então rodar mais linhas acha pouco. Os defeitos conhecidos
(NEWS e roadmap) estão em quatro lugares que a cobertura não enxerga:

| Classe | Exemplos |
|---|---|
| Estados raros da simulação | consumidor sem presas (#354); corrida que começa vazia com `evolution` (28/12) |
| Combinação de opções | gradiente de `trait_attack` com `interference` (2zzv); `evolution` com linhagens (#317) |
| Entrada aceita e ignorada em silêncio | nomes só nas colunas em `handling`; espécie repetida em `attack`; argumento errado em `predict()` (28/12) |
| Alinhamento por posição em vez de nome | `coords` e `env` (28/12, abaixo) |

Os testes escritos à mão conferem o caso em que se pensou. As frentes abaixo geram os casos.

## Frentes, em ordem de retorno esperado

A ordem é julgamento meu, a partir da tabela acima e do piloto.

1. **Configurações sorteadas no motor de populações** (`data-raw/bughunt_engine.R`, pronto).
   Sorteia opções de `simulate_metacommunity()` e cobra relações que valem para qualquer
   configuração: abundâncias válidas; mesma semente, mesmo resultado; opção "desligada" igual a
   opção ausente; T passos iguais aos T primeiros de uma corrida maior; `record_steps` não muda
   o fim; ordem de espécies e sítios não importa sem sorteio. Falta incluir: vários traits,
   `loci`, `two_class`, `variance_selection`, `trait_attack`, `kernels`, `dispersal_time`,
   `pool_from`, `counterfactual`, `env_cue` e paisagem explícita (`immigrant_selection` só foi
   recusado no piloto, por precisar dela).
2. **O mesmo nos outros dois motores**, `simulate_individuals()` e
   `simulate_evolving_metacommunity()`, com relações próprias: indivíduos nunca acima dos
   microsítios; frequências alélicas entre 0 e 1; toda espécie viva é ponta da árvore; idades
   de chegada nunca maiores que a idade da linhagem.
3. **Nomes e ordem em todas as funções de análise.** Embaralhar sítios, espécies e indivíduos em
   cada argumento com nomes. Resultado aceito: igual, ou erro claro. Diferente em silêncio é
   bug. Também com nomes em só um dos lados, repetidos, ou parecidos com números.
4. **Argumentos sem efeito.** Para cada argumento das 155 funções, mudar o valor e ver se a
   saída muda. Se não mudar, tem de haver aviso ou uma frase na ajuda.
5. **Entradas degeneradas.** Uma espécie, um sítio, linha ou coluna de zeros, trait constante,
   `NA`, politomia, árvore não ultramétrica, tibble, fator. Resultado aceito: valor correto,
   `NA` documentado ou erro que nomeia o argumento. Erro interno do R ("objeto não
   encontrado", "subscript out of bounds") é bug.
6. **Comparação com implementação independente.** Contra `ape`, `picante`, `vegan` e `cati` onde
   há equivalente, e contra a 0.19.0 com as mesmas sementes: toda diferença precisa de uma linha
   no NEWS que a explique.
7. **Auditoria da ajuda contra o código**, por leitor independente (subagente Fable, sem ver as
   conclusões daqui). Um passo calculado à mão por equação da ajuda. Foi o que achou o
   consumidor sem presas. Ordem: `trait_change()`, `simulate_individuals()`, `evolution_mv`,
   `population_shifts()`, `damocles_*`, que são grandes e têm menos validação externa.
8. **Teste dos testes** (mutação). Trocar de propósito `<` por `<=`, `+` por `-` ou um índice, e
   ver se algum teste falha. Mutação que sobrevive mostra linha coberta mas não conferida.
   Começar por `dynamics.R`, `trophic.R` e `evolution.R`.

## Regras

- **Diferença não é bug até ser explicada.** Primeiro conferir se a relação cobrada vale mesmo
  (no piloto, 9 das falhas eram do meu teste). Só então mexer no pacote.
- **Todo bug vira teste** que falha no código antigo e passa no novo, e linha no NEWS.
- **Procurar os irmãos.** Achado um, buscar o mesmo padrão no resto do pacote antes de fechar.
- **Se muda resultado:** listar que validações e artigos usam o trecho e rodar só essas de novo.
  Critério registrado não muda.
- **Gravidade:** (A) número errado sem aviso; (B) erro interno em uso válido; (C) mensagem ruim
  ou ajuda imprecisa. A e B bloqueiam a submissão; C entra se couber.
- **Quando parar:** frentes 1 a 6 completas e a última passada de cada uma, com sementes novas,
  sem A nem B. Na frente 1, 0 falhas em n configurações limita a frequência de falha a cerca de
  3/n (95%), só para as configurações que o sorteio alcança.

## Piloto (2026-12-28)

Frente 1, 6.000 configurações em cerca de 1 min, e uma amostra da frente 3:

| Achado | Gravidade | Situação |
|---|---|---|
| `coords` com nomes em outra ordem entrava pela posição, sem aviso, em `node_test()`, `pcps_test()`, `phylo_beta_test()` (`null` espacial), `trait_partition()` (`"msr"`) e `neutral_correlograms()` | A | corrigido, com teste |
| O mesmo com `env` e `coords` em `summary_stats()` | A | corrigido, com teste |
| Corrida com `evolution` que começa vazia e sem sementes parava com "objeto 'r_now' não encontrado" se registrasse passos | B | corrigido, com teste |
| `predict()`, `confint()` e três `summary()` ignoravam argumento inexistente | C | agora avisam |
| `simulate_metacommunity()` devolvia dois componentes `pool` | C | corrigido |

Depois das correções do motor: 0 falhas em outras 6.000 configurações com sementes novas (5.231
aceitas), ou seja, menos de cerca de 0,06% das configurações desse sorteio.

## Frentes 1 a 6 (2026-12-28)

Última passada de cada uma, com o código corrigido:

| Frente | Script | Resultado |
|---|---|---|
| 1 | `bughunt_engine.R` | 0 falhas em 1.427 configurações aceitas (sementes 300001+); antes, 0 em 3.939 |
| 2 | `bughunt_evolving.R`, `bughunt_individuals.R` | 0 falhas em 828 e 1.500 aceitas (sementes 300001+) |
| 3 e 5 | `bughunt_inputs.R` | 1.729 casos em 120 funções; só casos C da lista abaixo |
| 4 | `bughunt_arguments.R` | nenhum argumento de `simulate_metacommunity()` ignorado sem motivo |
| 6 | sem script guardado | contra a 0.19.0, 716 configurações comparáveis: 698 iguais e 18 explicadas (14 pelo #354, 4 pelo arredondamento de `pool_from`) |

Achados A e B, todos corrigidos e com teste (`test-rounding.R`, `test-site-names.R`,
`test-evolving-empty.R`):

| Achado | Gravidade |
|---|---|
| Nomes de sítios em outra ordem usados pela posição: `env_surrogates()` e listas de surrogates, `observe_detection()`, `sample_individuals()`, `kernel_sigma()`, funções de paisagem e de rio, `growth_rates()`, `simulate_static()` | A |
| O mesmo onde a ajuda pedia a mesma ordem, mas nada conferia: `baseline`, `folds`, `group` de `wright()`, `W`, `plot_phylo_beta()` | C, corrigido |
| Espécie inicial sem indivíduos dada como viva até o fim em `simulate_evolving_metacommunity()`; `range_history()` parava com erro interno | A e B |
| `pool_from` com `dispersal = 1`, e `"two_class"` com `deterministic = TRUE`: erro por arredondamento | B |
| Pontas a distância 0, sítios iguais, `NA` em sítio ou espécie, árvore sem comprimentos, uma espécie com `null = "bm"` | B |

Ficam para depois (C, erro interno em entrada inválida ou ordem que a ajuda já define):

- C2: ordem de `coords` em `rigid_permutations()` (avisa) e `patch_permutations()`.
- C7: passos fora de ordem em `persistence()` e `temporal_null()`; a ordem dada é a do tempo.
- C9: fator em `biogeography` de `node_test()`; trait de texto em `nested_variance()`; fator de um
  só nível em `trait_flex()`; matriz em `trait_change()`.
- C10: tabelas com zero linhas. C11: trait todo `NA` ou infinito.
- C12: `NA` em `regimes` de `trait_ou()`; pontas repetidas em `species_traits()`.
- C13: evento só com zeros em `rigid_permutations()`; nome ausente em `mc_data[...]`; matriz em
  `env_over_time()`; todos os sítios no mesmo ponto em `spatial_folds()`.

**Não coberto:** `abc_*()`, `run_scenarios()`, `rescue_partition()`, `trait_gradient_bayes()`,
`as_herodotools()`, `critical_rate()`, `animate_food_web()` e a maior parte dos métodos S3; nos
motores, a correção estatística (só foram cobradas identidades), corridas longas e árvores grandes.

## Frente 7: ajuda contra código (2026-12-28)

Três leitores independentes (subagentes Fable), sem ver as validações nem estas notas, recalcularam
por fora o que a ajuda afirma: atributos e DAMOCLES; indivíduos, evolução com vários traits,
loci, especiação e dormência; funções de análise e ABC. Nenhuma equação saiu errada nos caminhos
padrão. Os defeitos, todos com teste em `test-help-audit.R` que falha no código antigo:

| Achado | Gravidade |
|---|---|
| Vetor por espécie ou por sítio com nomes em outra ordem usado pela posição nos três motores (`dispersal`, `genetic_var`, `omega`, `microsites`, `env_time` etc.), enquanto `trait_change()` e `sample_individuals()` liam os mesmos valores pelo nome | A |
| `summary_stats()` de array com um sítio trocava espécies por sítios | A |
| `run_scenarios()` (e `abc_table()`, `abc_ppc()`, `abc_sequential()`) empilhava estatísticas pela posição | A, só com `summarise` de ordem variável |
| `trait_flex()` e `population_shifts()` com abundância ou ambiente inválidos; `start` de `damocles_fit()` fora de ordem | A |
| Erros internos: fator ausente em `nested_variance()`, árvore sem raiz nos regimes, `spatial_folds()` com um bloco por sítio, nomes de `prior` com espaço | B |
| `record_steps` fracionário gravava zeros; `NA` em `env_time`; `extinctions` depois da extinção total; textos de ajuda | C |

O padrão é o mesmo das frentes 1 a 6: posição em vez de nome. O auxiliar `by_reference()`
(`R/checks.R`) concentra agora a regra: nomes iguais em outra ordem são seguidos, nomes só em
parte iguais param, outros rótulos são ignorados.

**Fica para decidir:** com `evolution`, a germinação de `env_cue` segue o ótimo da espécie em
`traits`, e não a média genética da população. A ajuda agora diz isso; mudar o código mudaria o
modelo. **Não conferido pelos leitores:** `variance_selection`, `immigrant_selection` e variância dos
fundadores com um trait; `cue_half`; seleção de habitat com banco; `kernel_group`, `dispersal_time` e
`habitat_time` no motor evolutivo.

## Frente 8: teste dos testes (2026-12-28)

`data-raw/bughunt_mutants.R` trocou um operador ou uma constante por vez nos três arquivos do motor
de populações, na versão da `main` `eac52c7f`, e rodou os testes que passam pela linha trocada.

| Arquivo | Mutações | Detectadas | Sem teste | Sobreviventes |
|---|---|---|---|---|
| `evolution.R` | 189 | 147 | 8 | 34 |
| `trophic.R` | 325 | 269 | 9 | 47 |
| `dynamics.R` | 1.045 | 699 | 22 | 324 |

As "sem teste" são valores padrão de argumentos. Em 66 das 324 de `dynamics.R` só os 40 arquivos de
teste mais rápidos foram tentados. As sobreviventes foram lidas uma a uma; a classificação é minha,
não de um segundo leitor.

**Lacunas reais**, agora com teste calculado à mão em `test-mutants.R`: mistura de sementes com
residentes (médias, variância, desequilíbrio, classes); as duas classes de `immigrant_selection`
com plasticidade e com campo trófico; fluxo gênico e fundadores com variância dinâmica e
reprodução sexuada; sobreviventes e recrutas da loteria; taxas que a seleção de habitat compara
(sem evolução, com banco, com loteria e evolução); evolução com mais de um passo por geração;
carga de migrantes; espécie só no banco, com uma semente; momentos dos imigrantes selecionados; recursão de Bulmer. Em `dynamics.R`,
131 das 324
agora são detectadas: 124 por esse arquivo sozinho e as outras por testes que ficaram fora do
limite de 40. **Nenhum teste novo achou erro no código.**

As 193 que restam são, pela minha leitura, de três tipos: equivalentes (`>` por `>=` onde o peso é zero, preenchimentos
sobrescritos, `drop`), textos de erro de entrada inválida, e a impressão de `print()`.

**Não coberto:** os outros arquivos de `R/`, inclusive `evolution_mv.R`, `loci.R`, `evolving.R` e
`simulate_individuals.R`; e trocas que não são de um só operador, como um índice ou um nome.
