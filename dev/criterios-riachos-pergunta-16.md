# Comparação empírica do pacote A, pergunta 16 (cabeceiras): critérios

Escrito em 2026-12-31, **antes de abrir a composição**. Complementa `plano-pacote-monopolizacao.md`
(H16a) e segue o fluxo de `criterios-comparacao-empirica.md` (pergunta 7).

## Pergunta

Nas cabeceiras, a composição se afasta mais da prevista pelo ambiente local, como se espera de
isolamento com monopolização? A hipótese da posição na rede (Brown & Swan 2010) prevê o contrário:
seleção local mais forte nas cabeceiras, logo menos desajuste ali. E, se houver desajuste, os dados
separam evolução de simples limitação de dispersão?

## Dados

**Green et al. (2022, doi:10.1002/ecm.1520; dados doi:10.5061/dryad.2fqz612qw, CC0):** 4 redes, 79 pontos ao
longo do canal: Cascade (11), Evolution (21), Rae (11) e Rock Creek (36). Ficam fora:

- Kern, sem tabela de ambiente; os pontos YLS e RLS1, cujos códigos diferem entre as tabelas;
- os pontos `Outlet.*` de Bubbs: visitas repetidas (2003 a 2012) às mesmas saídas de lago, com códigos
  de tratamento de peixes.

Só gêneros de insetos. Saem famílias e grupos acima (Capniidae, Chironomidae, Muscidae,
Blephariceridae) e os não insetos (Arachnida, Euhirudinea, Hirudinea, Hydra, Hypsibius, Nematomorpha,
Nemertea, Oligochaeta, Ostracoda, Pisidium, Planorbidae, Pleuroceridae, Turbellaria).

**Fora desta análise:** Milesi & Melo (2026), o melhor desenho para a H16a, fica fechado até os autores
responderem sobre o uso (email enviado pelo usuário em 2026-12-30). Siqueira et al. (2020): os arquivos não
trazem a posição na rede, e as coordenadas só dariam distância geográfica entre riachos pequenos.

**Já lido:** documentação, coordenadas, distâncias, nomes de táxons, número de táxons e riqueza média
dos pontos (12,8, com todos os grupos). Uma inspeção de cabeçalhos mostrou também algumas linhas de
Siqueira et al. e duas de ambiente de Green et al. Nada foi resumido nem usado aqui.

O ambiente é aberto agora, porque as simulações são condicionadas a ele: nelas, posição e ambiente se
confundem exatamente como no campo.

## Simulações

As quatro redes, isoladas entre si, com os pontos na distância real da cabeceira, pontos não amostrados
a cada 400 m no canal e tributários curtos sorteados (30% dos pontos). Motor de `mono_engine.R`, 1000
passos. Os seis modelos da pergunta 7, com os mesmos priors de h², plasticidade, dispersão, nicho,
amplitude, competição e pool (1 a 2 x os táxons observados), mais:

| Parâmetro | Prior |
|---|---|
| escala da dispersão rio abaixo | log-uniforme, 200 m a 5 km |
| razão entre rio abaixo e rio acima | log-uniforme, 1 a 4 |
| correlação do gradiente medido com o ambiente real | U(0,5; 1) |

Gradiente medido: primeiro eixo da PCA de temperatura, condutividade, pH, vazão (raiz quadrada, porque
um ponto tem vazão zero) e clorofila (logaritmo). Elevação fica fora, porque é posição. O oxigênio também:
a mediana na rede Rae é de 26 mg/L, impossível em água, o que sugere outra unidade ou erro. 1000 jobs de 8 simulações
(sorting, priority, broad, plastic, 2 x evolution, 2 x both).

**Controle sem posição:** outras 500 simulações de sorting e 500 de evolution com os mesmos pontos e
ambiente e dispersão igual entre todos os pontos (paisagem implícita). Nelas a posição não tem efeito
por construção.

## Medidas

- **Desajuste** de um ponto: distância, no gradiente medido, entre o ponto e a média dos centros de
  nicho das suas espécies, ponderada pela abundância relativa, com os centros calculados **sem** aquele
  ponto.
- **Posição:** proximidade da cabeceira, o posto da distância à cabeceira dentro da rede, com sinal
  trocado.
- **T, medida principal:** correlação parcial entre desajuste e posição, descontando a rede e o
  gradiente (linear e quadrático). T > 0: mais desajuste nas cabeceiras.
- Outras medidas de posição: correlação parcial, do mesmo modo, da riqueza, da dominância e da
  singularidade da composição (LCBD) com a posição; correlação entre a posição e a dissimilaridade para o
  vizinho rio abaixo; diferença do R² do gradiente entre a metade de cima e a de baixo.
- Composição e gradiente: as 8 medidas da pergunta 7.

## Parte A: o padrão (roda sempre)

O p de T vem da distribuição de T no **controle sem posição** (as 1000 simulações, bicaudal), que
carrega a confusão entre posição e ambiente. Porque depende de priors, vem também o p de 4999 rotações
circulares do desajuste residual dentro das redes. Padrão só com os dois p < 0,05.

| Resultado | Leitura |
|---|---|
| T > 0 | desajuste maior nas cabeceiras: compatível com isolamento, por limitação de dispersão **ou** monopolização |
| T < 0 | compatível com a hipótese da posição na rede |
| sem padrão | relatado com o poder: fração das simulações de cada modelo em que T seria detectado |

Se o poder for menor que 0,5 em todos os modelos, "sem padrão" não é evidência de ausência.

## Parte B: atribuição a evolução (com portões)

- **B1. Existe o que detectar?** Diferença de M (monopolização) entre o terço de cima e o resto dos
  pontos, nas simulações com evolução. Passa se a média é positiva, com IC 95% que exclui 0, **e** a
  diferença é de 0,05 ou mais em pelo menos 5% delas. Senão, o próprio modelo não prevê mais monopolização
  nas cabeceiras destas redes, e a H16a não pode ser testada com estes dados; isso é o resultado da
  parte B. A exigência da média positiva foi escrita depois do piloto, que já a mostrava negativa.
- **B2. Poder.** AUC de evolução contra os quatro modelos sem evolução, e contra a plasticidade, só com as
  6 medidas de posição. Menor que 0,65 em qualquer dos dois: os dados não atribuem o padrão da posição a
  evolução, e não há veredito.
- **B3. Calibração** e **B4. ajuste:** como P2 e P3 da pergunta 7 (percentil 99 da distância de
  Mahalanobis, 14 medidas; uma revisão de priors permitida).
- **Veredito "indício de evolução":** B1 a B4 passam, T > 0 com padrão, P(E) >= 0,90 com todas as medidas e
  P(E) > 0,5 só com as de posição. Sem trait, "indício" é o máximo. Senão, "não resolvido".

## Robustez da parte A

Sem cada rede; com o logaritmo da distância ao lago rio acima como covariável; com o segundo eixo da
PCA somado ao desconto; com o ambiente centrado dentro de cada rede antes da PCA; só com táxons em 5 ou mais pontos; com presença e ausência. "Robusto" se o
sinal de T se mantém em todas e o p de rotação fica < 0,05 em 75% ou mais; se não há padrão, robusto se
ele também falta em 75% ou mais.

## O que não se conclui

- Compatível não é demonstrado; sem trait nem experimento, nada separa monopolização de outras causas.
- Quatro redes, um só ano em cada (2011, 2018, 2019): ano e rede se confundem.
- Os lagos no meio do canal reiniciam a fauna e o motor não os representa; daí a covariável.
- Gênero junta espécies com ótimos diferentes, o que esconde trocas entre elas.
- Um só gradiente. Desajuste também mede o que falta no gradiente.

## Piloto (16 jobs, sementes próprias)

Lidos custo, valores ausentes, riqueza, M e, só do ambiente real, o eixo da PCA. São 80 gêneros de
insetos. O primeiro eixo explica só 31% da variação do ambiente. A posição se correlaciona com ele em
-0,71 a -0,86 em três redes (0,15 em Cascade), então o desconto do gradiente tira boa parte da posição, e o
poder pode ser baixo. M médio de 0,03 a 0,05 com evolução; a diferença entre cabeceira e resto foi
**negativa** (-0,02 e -0,04). O modelo de nichos largos dá M de 0,16 sem evolução: ali o índice falha,
porque muitas espécies somadas, e não a adaptação, barram a melhor. M só é usado nos modelos com
evolução, de nicho estreito. Custo: 1,6 h com 16 núcleos.

Qualquer mudança depois do commit entra como emenda datada, com o que já se tinha lido.

## Emenda 1, de 2026-12-31, com as simulações em andamento e a composição fechada

1. **Rotações.** Depois de girar o resíduo, a rede e o gradiente são descontados de novo
   (Freedman-Lane), porque o resíduo girado deixa de ser ortogonal a eles. Com ruído puro o teste rejeita
   4% a 5%; com ruído autocorrelacionado ao longo do rio (AR(1) de 0,6), 10%. É, portanto, um pouco liberal,
   mais uma razão para exigir também o p do controle.

## Emenda 2, de 2026-12-31: entram os tributários pareados de Milesi & Melo

O usuário decidiu usar os dados antes da resposta dos autores: são públicos no Figshare
(doi:10.6084/m9.figshare.29314493), e o registro só não preenche o campo de licença. Uso local, com
citação do artigo (doi:10.1002/oik.12160); os dados não entram no repositório.

**Papel: análise principal da H16a.** São 9 bacias, cada uma com um tributário que deságua em riacho
pequeno (HT) e outro, do mesmo tamanho, que deságua em rio maior (MT). Pelo teste dos autores, as condições
abióticas não diferem (p = 0,37). Isolamento e ambiente ficam separados, ao contrário de Green et al.
18 pontos, 102 táxons de Elmidae, Ephemeroptera, Plecoptera e Trichoptera.

**Não é cego.** O resumo e os comentários do script publicado já dizem: HT tem menos espécies, fauna
aninhada na de MT e beta maior. Li também riqueza média (25,8), total por ponto (49 a 318) e o ambiente. O
**desajuste**, medida principal, não aparece no que li. Os três padrões publicados não contam como
confirmação; servem para ver que modelos os reproduzem.

**Previsões opostas.** Isolamento, por limitação de dispersão ou monopolização: desajuste maior em HT (D > 0).
Efeito de massa vindo do rio maior, a explicação dos autores para a fauna mista: desajuste maior em MT (D < 0).

**Medidas,** todas HT menos MT na mesma bacia: D, o desajuste, com os centros de nicho calculados sem o
ponto; log da riqueza; dominância; singularidade da composição; beta (Sørensen) entre os 9 HT menos entre os
9 MT; parte da fauna compartilhada no par (aninhamento). Mais as 8 de composição e gradiente. Gradiente:
primeiro eixo da PCA de temperatura, oxigênio, condutividade, velocidade, pH, profundidade e largura.

**Simulações:** 9 bacias de 20 pontos; HT e MT sorteados pela definição dos autores (ordem 1 ou 2, receptor de
ordem até 2, ou 3 ou mais). Ambiente real nos 18 tributários e nos 18 receptores, que os autores também
mediram. Total de indivíduos por ponto igual ao real. Mesmos seis modelos, 600 jobs, e o controle sem
posição em todos (1200 simulações). Priors como acima, menos: escala da dispersão ao longo do rio
log-uniforme de 0,5 a 5 trechos; **voo dos adultos** para qualquer ponto de qualquer bacia, 1% a 50% dos
emigrantes, log-uniforme; competição entre espécies U(0,2; 1). Os dois últimos foram escolhidos depois
de um piloto em que, sem voo, sobravam 3 a 4 espécies por ponto e muitos ficavam vazios.

**Parte A:** p do controle, bicaudal, e p das 512 trocas de sinal dos 9 pares. Padrão só com os dois < 0,05.
**Parte B:** portões B1 a B4 e veredito como acima, com D no lugar de T, as 6 medidas pareadas no lugar das de
posição, e M de HT menos M de MT em B1.
**Robustez da parte A:** sem cada bacia; com o segundo eixo da PCA; com as 5 variáveis sem tamanho
(profundidade e largura fora); só táxons em 3 ou mais pontos; presença e ausência. Mesma regra dos 75%.

**Se os dois conjuntos divergirem,** vale o de Milesi & Melo para a H16a, porque o de Green confunde posição
e ambiente; a divergência é relatada.

**Limite próprio:** com 9 pares e centros de nicho estimados em 17 pontos, o poder pode ser baixo. Ele é
relatado antes de abrir a composição.

## Emenda 3, de 2026-12-31: a rede real de Milesi & Melo, a pedido do usuário

Feita antes de qualquer rodada completa dos tributários e com a composição sem analisar. Substitui as bacias
sorteadas da emenda 2; medidas, partes A e B e robustez não mudam.

**Traçado** (`data-raw/tributary_map.py`), a partir da Figura S1 do artigo: coordenadas pelo graticulado (um
pixel = 41 x 47 m; datum não informado, tratado como SIRGAS 2000), canais por afinamento da imagem, sentido
do fluxo por inundação a partir das saídas, com o relevo do Copernicus GLO-30. Conferências:

- 99% dos trechos descem no relevo, cerca de 1 km a jusante;
- os 18 pontos ficam a até 205 m da ponta da seta e caem em canais finos; conferidos a olho;
- a menos de 2 km há em média 5,4 pontos de rio grande (4 pixels ou mais) perto dos HT e 11,6 perto dos MT,
  como o desenho dos autores exige;
- a altitude do mapa e a da tabela têm correlação de 0,81.

**Bacias 6 e 8 parecem trocadas** entre a figura e a tabela de ambiente: com a troca, o erro das altitudes
cai de 54 para 28 m, a melhor das 36 trocas de duas bacias. As simulações usam a troca. Isso só decide onde fica
o ambiente de cada bacia na rede simulada; a análise dos dados não usa o mapa. Confirmar com os autores.

**Simulações:** 180 pontos por rodada: os 18 tributários, os 18 receptores e 144 pontos do canal a até 15 km,
sorteados a cada rodada, mais densos perto dos tributários. Distâncias reais ao longo do canal, separando rio
abaixo e rio acima, e em linha reta para o voo. A bacia 6 sai do mapa antes de encontrar as outras: a ela
só se chega voando. Priors novos: escala ao longo do canal, log-uniforme de 0,2 a 5 km; escala do voo,
log-uniforme de 1 a 20 km. Ambiente medido nos 36 pontos; nos outros, média dos medidos de mesmo porte
ponderada pela distância, mais variação própria.

**Limites:** 180 pontos representam cerca de 4000 km de canal, então a dispersão é entre vizinhos mais
distantes que os reais; todos os pontos comportam o mesmo número de indivíduos, o que subestima os rios
grandes como fonte. Coordenadas e rede vêm de uma figura publicada e não são versionadas.

## Emenda 4, de 2026-12-31: coordenadas e drenagem enviadas pelos autores

Adriano Melo enviou as coordenadas dos 18 pontos e um KMZ com a drenagem vetorial de São José dos Ausentes
e Bom Jesus. Feita antes da rodada dos tributários, que não havia começado, e com a composição sem analisar.
Substitui o traçado da Figura S1 (emenda 3); medidas, partes A e B, robustez, priors e os 180 pontos por
rodada não mudam. Preparo em `data-raw/tributary_network.py`.

**Corrige a emenda 3: as bacias 6 e 8 não estão trocadas.** A numeração da figura difere da ordem do arquivo de
coordenadas (Divisa, Lajeadinho, Marcos, Santa Rosa, Sepultura, Cerquinha, Touros, Patos, Manuel Leão) em
seis das nove bacias. Nessa ordem, as altitudes do relevo e da tabela diferem em 30 m (p = 0,0002
contra ordens ao acaso; correlação de 0,95); na numeração da figura, em 57 m. A troca 6-8 daria 33 m, quase o
mesmo, porque várias bacias têm altitudes parecidas: a ordem do arquivo é adotada por ser a dos autores e
a de menor erro das três. É inferência, não informação deles. A análise dos dados não usa essa ordem.

**Dois pontos usam o UTM da planilha**, que diverge da latitude e longitude: Lajeadinho1 (1,8 km) e Manuel1
(181 m). O UTM fica mais perto de um riacho nos dois casos; no primeiro, a latitude e longitude cai em
outra bacia, e o UTM coincide com a figura.

**Encaixe:** cada ponto vai para o canal mais próximo de até 8 nascentes, a até 60 m. Em Marcos2 e Santa Rosa2
só há um rio grande por perto: o tributário não está na base e vira uma nascente que deságua nele. O
receptor começa na primeira confluência com um ramo de pelo menos metade do tamanho. Rio grande: 50 nascentes
ou mais. A menos de 2 km há em média 0,1 ponto de rio grande perto dos HT e 4,7 perto dos MT.

**Limites:** o Rio Pelotas, divisa do estado, não está na base; as bacias que deságuam nele em pontos
diferentes só se ligam pelo voo. Os arquivos dos autores não são versionados.

## Portões de Green et al., de 2026-12-31, antes de abrir a composição

Rodada completa: 999 de 1000 jobs. O job 425 falhou no cálculo das medidas (modelo de plasticidade, covariável
indefinida em `position_stats()`), não no motor; fica de fora inteiro.

- **B1 falha, com o sinal contrário a H16a:** M na cabeceira menos o resto = -0,019 (IC 95%: -0,021 a -0,016);
  6,8% das simulações com diferença de 0,05 ou mais, contra 16,1% com -0,05 ou menos.
- **B2 falha:** AUC das medidas de posição de 0,63 contra todos e 0,62 contra a plasticidade (mínimo 0,65).
- **B3 passa.** T quase não detecta nada nas simulações: 1 a 4% por lado, em todos os modelos.

Em Green só resta a parte A, sem atribuição a evolução.

## Parte A de Green et al., de 2026-12-31

**Sem padrão.** T = -0,155 (p do controle = 0,19; p das rotações = 0,24; 79 riachos, 80 gêneros). Robusto: nenhuma
das nove variações tem p < 0,05; o sinal muda numa delas (ambiente centrado por rede). Como T detecta de 1 a 4%
por lado nas simulações com evolução, a ausência de padrão não é evidência contra H16a.

**B4 falha em todos os seis modelos** (acima do percentil 99), com poucas medidas fora do intervalo de 95% uma a
uma (t_lcbd em todos). A revisão de priors permitida não foi usada, porque B1 e B2 já impedem a atribuição.

## Portões de Milesi & Melo, de 2026-12-31, antes de abrir a composição

Rodada completa: 600 jobs, nenhuma falha; 104 de 6000 simulações sem medidas válidas.

- **B1 falha, com o sinal contrário a H16a:** M em HT menos em MT = -0,020 (IC 95%: -0,024 a -0,016); 7,5% das
  simulações com diferença de 0,05 ou mais, contra 18,3% com -0,05 ou menos.
- **B2 passa:** AUC das medidas pareadas de 0,73 contra todos e 0,71 contra a plasticidade.
- **B3 passa.**

Com B1 reprovado, não há atribuição a evolução; resta a parte A.

**Poder da parte A:** baixo. D sai do intervalo do controle em 1 a 4% das simulações por lado, exceto com
efeitos de prioridade (13% acima, 9% abaixo).

**Ressalva notada aqui, sem mudar o critério:** no controle sem posição, D tem mediana -0,28 (95% central: -0,64 a
0,10), porque o ambiente dos HT e dos MT não se distribui igual em torno dos centros. As trocas de sinal testam
D = 0, que não é o esperado sem efeito de posição: um D perto de -0,28 pode ser significativo nelas sem
significar nada. Quem decide é o p do controle; o critério de exigir os dois protege contra esse caso.

## Parte A de Milesi & Melo, de 2026-12-31

**Sem padrão.** D = -0,595 (p do controle = 0,086; p das trocas de sinal = 0,090; 9 pares, 3 com mais desajuste em HT).
Robusto pela regra: nenhuma das 13 variações tem p < 0,05 nas trocas de sinal. A direção é a do efeito de massa
(mais desajuste em MT), mas depende do gradiente: perto de zero sem as variáveis de tamanho (-0,07) e
positiva no segundo eixo (0,31; p do controle = 0,010; p das trocas = 0,14). O p do controle também fica
abaixo de 0,05 sem as bacias 1, 4 ou 7.

**B4:** quatro modelos passam (percentis 94 a 97: both, broad, evolution, plastic); sorting e priority não. Nenhum
reproduz, no intervalo de 95%, a menor riqueza de HT (log da razão = -0,62) e o aninhamento (0,27) publicados.

**Os dois conjuntos concordam:** sem padrão na parte A, e M menor na cabeceira nas simulações com evolução (B1).

**Exploratório, sem critério prévio:** nos dois conjuntos simulados, M e a diferença negativa de M crescem com a
dispersão e com a competição. Leitura possível: monopolizar exige que chegue um colonizador para ser
barrado, e à cabeceira chegam menos. Não foi testado.

**Correção, no registro:** essa leitura não combina com as simulações de 2zzzu, em rede ideal, onde mais imigrantes
dão menos M em todas as células e a cabeceira tem M maior com dispersão intermediária (+0,07). A causa da
diferença de sinal entre os dois estudos fica em aberto.

**Resolvido depois (ROADMAP, 2zzzx):** o sinal muda com pool maior e competição menor entre espécies juntos, não
com as redes reais.
