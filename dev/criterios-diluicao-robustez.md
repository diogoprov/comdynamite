# O mapa do sinal com outra seleção e outro crescimento: desenho e critérios

Escrito em 2027-01-01, antes de qualquer simulação de indivíduos nestes cenários. Aprovado pelo Diogo em 2027-01-01, antes da rodada. As previsões estão
em `data-raw/genetic_dilution_robustness_theory.rds`, feitas por `data-raw/genetic_dilution_robustness_theory.R`. O script da
rodada ainda não existe. Os dados serão todos simulados.

## Pergunta

O mapa anterior usou uma só força de seleção e uma só dispersão. O sinal do efeito de mais espécies maladaptadas continua
previsível quando as duas mudam?

## O que muda

- **Seleção:** σ² = 50 (mais forte), 100 (a do mapa) e 200 (mais fraca).
- **Emigração:** d = 0.1 (a do mapa) e 0.5. No modelo de ilha, os imigrantes são fixados à parte. Por isso `d` só reduz o
  crescimento, para (1−d)·5, e com ele o número de residentes, de cerca de 300 para cerca de 120. **Não é um teste de mais fluxo
  gênico**; esse papel é do número de imigrantes, que já varia. No artigo, o nome certo é "crescimento menor".

## Previsão, fixada antes

Uma recursão determinística da distribuição inteira de valores genéticos, só com os parâmetros: nada é medido nas simulações nem
ajustado. Ela prevê três coisas:

1. Com poucos imigrantes, a seleção não muda o ponto em que o sinal vira.
2. Com crescimento menor, o sinal vira em competição mais estreita, ou no mesmo nível, nunca em mais larga.
3. Seleção fraca com muitos imigrantes elimina a dominante adaptada, e a pergunta deixa de existir.

Nível mais alto em que 8 espécies ajudam, competição gaussiana, D = 10 (entre parênteses, D = 15; "–": não há dominante adaptada
em nenhum nível; "nenhum": há, mas nunca ajudam):

| σ² | d | 1.8 imigrantes | 7.1 | 14.2 |
|---|---|---|---|---|
| 50 | 0.1 | 0.75 (0.90) | 0.50 (0.75) | 0.30 (0.50) |
| 50 | 0.5 | 0.50 (0.75) | 0.15 (0.50) | nenhum (0.30) |
| 100 | 0.5 | 0.50 (0.75) | 0.15 (0.50) | – (0.30) |
| 200 | 0.1 | 0.75 (0.90) | 0.30 (0.50) | 0.15 (0.30) |
| 200 | 0.5 | 0.50 (0.75) | – (–) | – (–) |

## Desenho

O mesmo motor de indivíduos do mapa, com σ² e d livres. Cinco cenários novos: todas as combinações, menos a do mapa. Formatos: sem
dependência do trait, gaussiano e pontiagudo, nos mesmos cinco níveis. 1, 4 e 8 espécies; 1.8, 7.1 ou 14.2 imigrantes por espécie
e por passo; D = 10 ou 15; 48 réplicas; sementes a partir de 20e6. São 47 520 ilhas, cerca de 15 minutos em 14 núcleos
(extrapolado de seis ilhas cronometradas com os parâmetros antigos).

Ficam fora o achatado, que não acrescentou nada ao mapa, e os assimétricos, que o artigo leva ao apêndice.

O sinal observado é definido como no mapa: mudança na defasagem em relação a 1 espécie, com IC de 95% que não inclui 0. Casos
indefinidos são contados e relatados. Células em que a maioria das ilhas de 1 espécie tem defasagem acima de 0.5 não entram em
R1 a R4.

## Critérios

- **R1.** A recursão acerta ≥ 95% dos sinais definidos e supera a melhor regra que só olha o nível, com o corte escolhido nos
  próprios dados.
- **R2.** A condição analítica do artigo, com G, N e x medidos nas ilhas de 1 espécie, acerta ≥ 90%.
- **R3.** R1 vale em cada um dos cinco cenários separadamente, com ≥ 90%. Cenário com menos de 20 sinais definidos é relatado, mas
  não conta.
- **R4.** Com o crescimento menor (d = 0.5 contra 0.1, σ² = 50 ou 200), o nível em que o sinal vira não sobe em ≥ 90% das
  combinações comparáveis e cai em mais da metade delas.
- **R5.** A dominante adaptada existe onde a recursão diz: nas células de 1 espécie com defasagem prevista < 0.4 ou > 0.6, a
  maioria das ilhas fica do lado previsto em ≥ 95%. Entre 0.4 e 0.6, só relato.

**Se falhar.** R1 ou R3: o artigo limita a condição ao cenário do mapa e diz isso no resumo. R2 com R1 cumprido: a forma simples vira
aproximação, e a recursão passa a ser o resultado. Em nenhum caso mudo o critério depois.

## O que já se sabia

- No mapa já rodado, a recursão acerta os 215 sinais definidos, inclusive os 6 que a condição analítica errou. É conferência
  posterior, mas sem ajuste.
- Nos cenários novos, a condição analítica concorda com a recursão em 91% das 504 células com dominante adaptada, e em 97% das 397
  em que a mudança prevista passa de 0.01. Por isso R2 pede 90%, não 95%.
- Uma regra que só olha o nível acertaria 84% das previsões (90% das que passam de 0.01). R1 tem, portanto, o que superar.
- A recursão ignora deriva e variação em G entre réplicas. Com cerca de 120 residentes, é aí que ela pode falhar.
