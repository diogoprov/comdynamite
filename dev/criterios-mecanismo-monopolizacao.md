# Por que mais imigrantes dão menos monopolização num caso e mais em outro

Escrito em 2027-01-01, depois de pilotos com sementes próprias (16 comunidades) e **antes da rodada completa**.
Scripts: `data-raw/monopolization_mechanism.R` e `data-raw/monopolization_mechanism_analysis.R`.

## Pergunta

M é a fração de sítios monopolizados. Com 10 espécies no pool e competição entre espécies igual à de dentro, M cai
com o número de imigrantes; com 100 espécies e competição menor que 1, sobe (ROADMAP, 2zzzx). Por quê?

## Como M se decompõe

Um sítio conta como monopolizado se passa por três etapas:

1. **chegada**: a melhor espécie está ausente (menos de 1% dos indivíduos);
2. **bloqueio**: ela não cresce entre os residentes como eles são;
3. **fundadores**: cresceria se os residentes tivessem os ótimos originais.

M é o produto das três probabilidades condicionais. O bloqueio depende do peso L dos residentes, que se separa de forma
exata (fórmula no cabeçalho do script):

- **empacotamento**: mais espécies efetivas ocupam mais do que é comum a todas. Vale 1 se a competição é 1;
- **subsídio**: indivíduos acima do que o sítio sustentaria fechado;
- **adaptação**: crescimento médio dos residentes, que os genes de fora reduzem.

## Hipóteses

- **H0, a que motivou o estudo (empacotamento).** Mais imigrantes trazem mais espécies residentes, e elas somadas bloqueiam
  mais. O empacotamento responde por metade ou mais do efeito dos imigrantes sobre o bloqueio.
- **H1, etapa limitante.** O sinal muda porque muda a etapa que limita M. Onde M cai, responde a chegada; onde
  M sobe, o bloqueio.
- **H2, o efeito sobre o peso não se inverte.** Mais imigrantes aumentam L também onde M cai.
- **H3, diluição genética.** Com o mesmo total de imigrantes, mais espécies entre eles aumentam L, mesmo com
  competição 1, e só com evolução.
- **H4, caso intermediário.** Com 100 espécies e competição 1, M cai pela etapa dos fundadores.

## Desenho

**Ilhas, o experimento.** Ilhas independentes, cada uma com as suas fontes. Cruza número de espécies entre os
imigrantes (1, 2, 4, 8, 16), imigrantes por passo (0,1 a 25,6), chegada da melhor espécie (não ou sim, com tantos
imigrantes quanto cada uma das outras), competição (1; 0,95; 0,8) e evolução (h2 de 0 e 0,3). Todas as residentes vêm
da mesma distância ambiental, 15, e a invasora de 5: mais espécies não trazem uma mais adaptada.

**Redes, o padrão.** Rio ideal e sítios ao acaso num plano, 50 sítios, pool de 10, 25, 50 e 100, competição de
1, 0,95 e 0,8, dispersão de 0,01, 0,03 e 0,1. Controle sem evolução. Nas redes de Green e de Milesi & Melo, pool de 10 e 100,
competição de 1 e 0,8, dispersão de 0,01 e 0,1. O plano testa se o resultado vale fora de rios.

224 réplicas. Nas redes, compara-se, dentro de cada paisagem, a metade dos sítios com mais imigrantes com a outra.

## Regras de decisão

Cantos, média de todas as dispersões: **cai** = pool 10, competição 1; **sobe** = pool 100, competição < 1. IC 95% por
bootstrap das comunidades (1000).

- **Portão P1, no rio ideal:** a diferença de M é negativa em "cai" e positiva em "sobe", com IC que exclui zero. Sem
  isso não há inversão a explicar. Cada outra rede que passa conta como generalidade; a que não passa é relatada.
- **Portão P2:** sem evolução, M < 0,01 em todas as células das redes.
- **Uma etapa explica** a diferença se tem o mesmo sinal, IC que exclui zero e metade ou mais dela (Shapley sobre as
  três).
- **H1, sim:** no rio ideal, a chegada explica "cai" e o bloqueio explica "sobe". **Em parte:** só um dos dois.
- **H0, sim:** em "sobe", no rio ideal e em pelo menos mais duas das três redes, o empacotamento é metade ou mais da soma
  dos três componentes. **Em parte:** menos da metade, com IC acima de zero em todas.
- **H2, sim:** a diferença de log L é positiva, com IC que exclui zero, nos dois cantos do rio ideal.
- **H3, sim:** nas ilhas, com 25,6 imigrantes e sem chegada da invasora, log(L - 1) sobe de 1 para 16 espécies com
  competição 1 e evolução (IC acima de zero), e o IC inclui zero sem evolução ou o efeito é menos de um quarto.
- **H4, sim:** no rio ideal, M cai no canto intermediário e a etapa dos fundadores explica.
- **Experimento de chegada (apoio a H1):** nas ilhas com chegada, 16 espécies e competição 1, a ausência da melhor
  espécie cai de 0,1 para 25,6 imigrantes, e com 0,1 imigrante é menor com competição de 0,8 que com 1.

## O que os pilotos mostraram

1. A suspeita de que M contasse empacotamento sem evolução não se confirmou: M de 0 a 0,001 com h2 = 0.
2. O empacotamento existe, mas é pequeno; subsídio e adaptação são maiores e quase se cancelam. H1, H2 e H4 foram
   escritas depois disso.
3. H3 não foi prevista: apareceu no piloto das ilhas.
4. No plano, "cai" teve IC que inclui zero. Por isso 224 réplicas, e não 112.

Só H0 veio antes dos pilotos. As outras não são previsões cegas; a rodada completa as confirma com sementes novas.

## Limites previstos

Variância genética constante; competição independente do trait. Subsídio e adaptação não são independentes: o mesmo
imigrante mal adaptado soma indivíduos e reduz o crescimento médio, então a soma dos dois é mais segura que cada um. Um
componente é desligado tirando a sua tendência sobre os imigrantes, o que é uma conta, não um experimento. Nas
redes os sítios com mais imigrantes diferem também em posição; só as ilhas isolam a causa.

## Resultado (2027-01-01)

P1 e P2 passam. H1, H2, H3 e H4, sim; H0, em parte; experimento de chegada, sim. Números e limites em `ROADMAP.md`,
2zzzy, e em `dev/analise-mecanismo-monopolizacao.qmd`.
