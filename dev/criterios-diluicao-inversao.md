# Inversão de sinal na diluição genética: desenho e critérios

Fixados em 2027-01-01, depois do piloto e antes da rodada. Em `dev/criterios-diluicao-extensoes.md`,
E3 não foi cumprido, e continua assim. Ele pedia que, com imigrantes por espécie fixos e competição
dependente do trait, mais espécies deixassem a dominante mais adaptada nos dois motores. Os motores
partiam de inícios diferentes. Aqui o início é cruzado com o motor.

## Desenho

D = 15, 7.1 imigrantes por espécie e por passo, 1, 8 e 16 espécies, competição sem dependência do
trait (w = Inf) ou com w = 10. A primeira espécie começa **adaptada** (300 indivíduos no ótimo da ilha)
ou **como as fontes** (10 indivíduos). Motor de população: 1000 réplicas por célula, com G = 6 e, só
com w = 10, também com G = 14. Motor de indivíduos: 64 réplicas por célula, G livre. Ilha colapsada:
defasagem da mais abundante acima de 0.5. Sementes a partir de 17e6.

## Critérios

**S1. Inversão.** Com início adaptado, nos dois motores: de 1 para 8 espécies a defasagem cai com
w = 10 e sobe com w = Inf (IC de 95% sem incluir 0).

**S2. O início.** No motor de população, com G = 6, w = 10 e 8 espécies, o início como as fontes dá mais
colapsos do que o adaptado (IC de 95% da diferença todo acima de 0). No de indivíduos, com o início
como as fontes, ≤ 1% colapsa.

**S3. G livre evita o colapso com 16 espécies** (w = 10). Com G = 6 e início adaptado, ≥ 95% das ilhas do
motor de população colapsam. Com G = 14, ≤ 5% nos dois inícios, e a defasagem cai de 1 para 16
espécies (IC de 95% todo abaixo de 0). No de indivíduos, ≤ 5% nos dois inícios, e a G média da
dominante fica a até 1 unidade de 14.

## O que já se sabia

O piloto (224 réplicas no motor de população, 24 no de indivíduos, outras sementes) mostrou tudo isso:
3% contra 0% de colapsos em S2; em S3, 100% com G = 6 e 0% com G = 14, e G de 14.1 a 14.4 nos
indivíduos. O valor 14 foi escolhido pela G que surge ali. A rodada confirma o piloto; não é um teste às
cegas.
