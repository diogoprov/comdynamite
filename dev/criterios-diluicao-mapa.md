# Mapa da inversão de sinal na diluição genética: desenho e critérios

Fixados em 2027-01-01, depois do piloto e antes da rodada. Scripts: `data-raw/genetic_dilution_map.R` e
`data-raw/genetic_dilution_map_analysis.R`. Os dados são todos simulados.

## Pergunta

Com imigrantes por espécie fixos, quando mais espécies maladaptadas ajudam a dominante, e quando
prejudicam? A inversão depende do formato gaussiano usado até aqui?

## Previsão

Uma espécie adaptada está em equilíbrio, com defasagem x, N residentes, m = I/N, G, V e L = 1 + αN.
Chegam umas poucas espécies maladaptadas, a uma distância Δ = D(1−x) no trait. Por unidade de
competição que elas exercem:

- **carga:** a dominante perde residentes, e cada um recebe mais fluxo gênico;
- **seleção:** a média se afasta das recém-chegadas, na razão da inclinação da competição, a'(Δ)/a(Δ).

Os dois efeitos são proporcionais à competição exercida, que se cancela. O sinal não depende, portanto, do
número de espécies nem da força da competição delas. Com competição gaussiana de largura w entre as
médias, mais espécies ajudam se

w² < V · (1−m)(1−x)/x · (L−1)/L.

Nos outros formatos, 1/w² dá lugar a −a'(Δ)/(a(Δ)·Δ). Nos assimétricos entra também o deslocamento que a
competição dentro da espécie causa. Tudo é medido nas ilhas com **uma** espécie, sem parâmetro ajustado.

## Desenho

Motor de indivíduos, G livre, a primeira espécie começa adaptada. 1, 4 e 8 espécies; 1.8, 7.1 ou 14.2
imigrantes por espécie e por passo; D = 10 ou 15; 48 réplicas; sementes a partir de 19e6. Formatos:

- sem dependência do trait;
- por distância: gaussiano, achatado (potência 4) e pontiagudo (exponencial);
- assimétricos: os imigrantes, de trait maior, são competidores mais fracos ou mais fortes.

O nível é a competição que resta entre populações a 15 unidades, relativa à de populações iguais: 0.9,
0.75, 0.5, 0.3 e 0.15 (por distância); 0.75, 0.5 e 0.3 (mais fracos); 1.25, 1.5 e 1.7 (mais fortes).

Sinal observado: o da mudança na defasagem da dominante em relação a 1 espécie, se o IC de 95% não
inclui 0. Os casos indefinidos são contados, mas não entram em M1 a M3. Também ficam fora as células
em que já com uma espécie a defasagem passa de 0.5 na maioria das ilhas: ali não há dominante
adaptada.

## Critérios

- **M1.** Nos formatos por distância e sem dependência do trait, a previsão acerta ≥ 95% dos sinais e
  supera a melhor regra que só olha o nível, com o corte escolhido nos próprios dados.
- **M2.** Nos assimétricos, acerta ≥ 85%.
- **M3.** O sinal é o mesmo com 4 e com 8 espécies em ≥ 95% das células definidas nos dois casos.
- **M4.** Competição estreita ajuda em qualquer formato por distância: com nível ≤ 0.3, mais espécies
  ajudam em ≥ 90% das células.
- **M5.** Com mais imigrantes, a competição precisa ser mais estreita: o nível em que o sinal muda (8
  espécies) cai a cada aumento da imigração em ≥ 5 das 6 combinações de formato e distância.

## O que já se sabia

O piloto teve 8 réplicas e outras sementes. Nele a previsão acertou 100% (M1; a melhor regra, 95%) e 92%
(M2). M3 deu 100% e M4, 99%. M5 falhava (4 de 6), porque com pouca imigração o efeito é pequeno e o
cruzamento não aparecia; o cálculo também ignorava que a competição sem dependência do trait é o nível
1 de todo formato. Corrigido isso, M5 dá 6 de 6 no mesmo piloto. Com mais réplicas, mais casos perto do limiar ficam definidos, e
o acerto de M1 pode cair.

Os três erros do piloto estavam nos assimétricos com pouca imigração e D = 10. Não ajustei a previsão
a eles.
