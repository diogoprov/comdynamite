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

A conferir na frente 3: `baseline` de `summary_stats()` (a ajuda pede a mesma ordem, mas não
confere os nomes) e os demais argumentos posicionais.
