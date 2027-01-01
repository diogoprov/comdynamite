# O sinal da cabeceira: por que a monopolização muda de sentido entre dois estudos

Escrito em 2026-12-31, depois de pilotos com sementes próprias e **antes da rodada completa**. Scripts:
`data-raw/headwater_sign.R` (simulações) e `data-raw/headwater_sign_analysis.R` (análise).

## Pergunta

M é a fração de sítios monopolizados, e dM é M na cabeceira menos M no grupo de comparação. Em redes ideais
(ROADMAP, 2zzzu), dM = +0,07 com dispersão de 0,01. Nas redes de Green et al. e Milesi & Melo (2zzzw), dM = -0,02. O que
inverte o sinal?

**Já se sabe,** das simulações de 2zzzw:

- não é artefato do ambiente dos grupos: no controle sem posição, dM = -0,001 e -0,002, com IC 95% que inclui zero;
- dM fica mais negativo com dispersão e competição maiores e, em Green, com gradiente mais curto;
- voo, no intervalo usado, não se associa a dM. Por isso não é fator aqui.

## Desenho

Fatorial, sempre com evolução (h² = 0,3), nicho de 10, 1000 passos. 96 células, 112 comunidades por célula, a mesma
semente em todas as células de um job.

| Fator | Como em 2zzzu | Como em 2zzzw |
|---|---|---|
| Rede, com a sua definição de cabeceira | ideal, 50 sítios, nascentes contra o resto | Green (terço de cima contra o resto) e Milesi & Melo (HT contra MT) |
| Ambiente | sorteado, uniforme de 0 a 100 | de campo: agrupado no espaço, amplitude nominal de 70 |
| Espécies no pool | 10 | 100 |
| Competição entre espécies, relativa à de dentro | 1 | 0,95; 0,8; 0,6 |
| Dispersão | 0,01 e 0,1 | 0,01 e 0,1 |

Na rede ideal o ambiente "de campo" é simulado: mesma amplitude, agrupado ao longo do rio. Nas reais é o medido,
com ruído (rho = 0,75). Os outros parâmetros ficam perto do centro dos priors de 2zzzw.

## Portão

**P1. Os dois extremos reproduzem os sinais.** Média das duas dispersões, IC 95% entre comunidades: dM > 0 no canto
ideal (rede ideal, uniforme, 10 espécies, competição 1), e dM < 0 no canto de campo (rede real, ambiente de
campo, 100 espécies, competição 0,8). Vale por rede real. Se o canto ideal falhar na média, testa-se só com 0,01, onde
2zzzu achou o efeito, e isso é dito. Sem P1, a decomposição daquela rede é só descritiva.

## Hipóteses

- **S1, competição.** A igualdade exata entre espécies é um caso especial: dM > 0 com 1 e deixa de ser positivo com
  0,95 ou menos, **na própria rede ideal**. Mede-se na escada de competição, média dos outros fatores.
- **S2, pool.** Mais espécies tornam dM mais negativo.
- **S3, ambiente.** O gradiente curto e agrupado torna dM mais negativo.
- **S4, rede e definição.** Com os outros fatores iguais, as redes reais têm dM menor que a ideal. Para separar a
  definição da rede, as definições de Green e de Milesi & Melo também são aplicadas à rede ideal.

## Regras de decisão

- **Decomposição:** valor de Shapley de cada fator entre os dois cantos, média de todas as ordens de troca e das duas
  dispersões; IC por bootstrap das comunidades (2000).
- **Um fator contribui** se o IC 95% exclui zero e o efeito passa de 0,01 em módulo.
- **Um fator explica a inversão** se contribui e responde por metade ou mais da diferença entre os cantos, nas duas
  redes reais. Se nenhum chega à metade, a resposta é "combinação", com os fatores que contribuem.
- S1 só é "sim" se, na rede ideal, o IC de dM exclui zero com 1 e não é positivo em nenhum nível abaixo.
- M varia mais de dez vezes entre os níveis de competição; dM é relatado também como fração de M.

## Mecanismo (descritivo, sem veredito)

Imigrantes esperados por sítio: diferença entre os grupos, inclinação de M contra o log dos imigrantes dentro de cada
paisagem, e quanto de dM sobra depois de descontar imigrantes e distância ao centro do gradiente. Em 2zzzu, mais
imigrantes davam menos M.

## O que os pilotos mostraram (16 comunidades, sementes próprias)

1. Primeira versão, com competição de 1 e 0,6: M perto de 0,5 com 1 e de 0,02 com 0,6 (dispersão de 0,01). Daí a escada
   de quatro níveis. Tirou-se o ambiente de campo embaralhado, para caber no tempo.
2. Só 10 espécies, amplitude de 100 em todos: em Green, dM > 0 em todos os níveis de competição, ao contrário de 2zzzw.
3. Uma regressão nas simulações de 2zzzw mostrou o papel da amplitude em Green; ela passou de 100 para 70 no ambiente de
   campo. A regressão prevê dM de -0,02 a -0,05 em Green e -0,03 a -0,08 em Milesi & Melo no canto de campo.

As hipóteses S1 a S4 foram escritas depois desses pilotos; não são previsões cegas.

## Limites previstos

Milesi & Melo compara 9 sítios com 9, então dM é ruidoso nessa rede (IC de cerca de 0,06 para cada lado por célula, com
competição 1). Rede e definição de cabeceira só se separam na rede ideal. Variância genética constante e
competição independente do trait, como nos dois estudos.

## Resultado, de 2026-12-31

P1 passa nas duas redes. Veredito: **combinação**, com competição (64% em Green, 45% em Milesi & Melo), pool (39% e
39%) e ambiente (11% e 11%). S1 e S2, sim; S3, em parte; S4, não. Números e limites em `ROADMAP.md`, 2zzzx.

**Post hoc, sem critério prévio:** a escada de competição separada por pool e a inclinação de M contra os imigrantes em
cada pool. Estão no fim de `data-raw/headwater_sign_analysis.R`, com esse rótulo.
