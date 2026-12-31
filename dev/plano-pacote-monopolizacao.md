# Pacote A: monopolização no espaço e no tempo (perguntas 16, 7, 13 e 30)

**Rodado em 2026-12-30; resultados em `ROADMAP.md`, 2zzzu.** O texto abaixo é o desenho, como foi
fixado antes da rodada; só a seção da comparação empírica continua a ser atualizada.

Desenho de 2026-12-30. Nada do estudo completo foi rodado; só três pilotos curtos (sementes
901 a 924), que serviram para escolher a medida, os tamanhos e o custo. **Os pilotos já deixam
ver a direção de alguns efeitos.** Por isso o estudo usa outras sementes, e as previsões abaixo
que já vimos no piloto estão marcadas com (P): elas são confirmação, não descoberta.

Só `data-raw/` e `dev/`. Nada muda em `R/` nem na API.

## Pergunta do pacote

Onde, quando e com que rastro a adaptação local dos residentes fecha um sítio para uma espécie
que seria melhor ali?

| Pergunta | O que varia |
|---|---|
| 16. Cabeceiras isoladas monopolizam mais? | posição na rede e tipo de rede |
| 13. A dormência enfraquece a monopolização? | banco, ambiente parado, direcional ou flutuante |
| 30. Como a extinção de manchas a altera? | frequência e arranjo das extinções |
| 7. Ela deixa rastro nos dados? | o que o ecólogo mede, em comunidades com parâmetros sorteados |

## Literatura que orienta o desenho

- Urban & De Meester (2009, doi:10.1098/rspb.2009.1382): a adaptação do primeiro a chegar
  reduz o estabelecimento de um competidor equivalente.
- Loeuille & Leibold (2008, doi:10.1086/587745): monopolização local quando a dispersão é muito
  baixa, global quando dispersão e evolução são altas, e local quando o ambiente oscila muito
  rápido. Só três manchas.
- Leibold et al. (2019, doi:10.1073/pnas.1808615116): perturbação e colonização repetidas levam
  à monopolização local e à neutralidade regional.
- Thompson & Fronhofer (2019, doi:10.1073/pnas.1911796116): sob mudança, quem se adapta rápido
  segura a área e impede as outras de acompanhar o clima.
- Fielding & Pantel (2020, doi:10.3390/genes11121433): monopolização só com mudança muito rápida.
- Wisnoski et al. (2019, doi:10.1086/704168): o banco inibiria a monopolização sob mudança
  direcional e a facilitaria sob flutuação. Lin et al. (2024, preprint,
  doi:10.1101/2024.11.03.621703): o banco reforça a monopolização. Godineau et al. (2024,
  doi:10.1086/731402), uma espécie: o banco aumenta o atraso e também a persistência.
- Brown & Swan (2010, doi:10.1111/j.1365-2656.2010.01668.x) e a hipótese da posição na rede:
  seleção local nas cabeceiras, efeito de massa no canal principal. O suporte é misto (Schmera et
  al. 2017, doi:10.1111/fwb.12973; Henriques-Silva et al. 2018, doi:10.1111/ecog.03908).
  Nenhum dos dois lados considera evolução.
- Pantel & Hermann (2026, doi:10.1111/ele.70270): a evolução é detectável em dados de comunidade
  com modelos conjuntos, menos com dispersão e herdabilidade altas. Não testam monopolização.

Lidos por resumo ou por trecho nesta etapa; ler os métodos completos antes do manuscrito.

## Medida comum

Para cada sítio no fim da simulação, b é a espécie cujo ótimo **original** é o mais próximo do
ambiente. O sítio está **monopolizado** se as três condições valem:

1. b é menos de 1% dos indivíduos (ativos mais banco);
2. b, rara e com o ótimo original, não consegue invadir (crescimento abaixo de 0,005 por passo);
3. b invadiria se os residentes tivessem o ótimo original deles (crescimento acima de 0,005).

A condição 3 separa a monopolização do simples fato de b ainda não ter chegado. Os sítios em que b
está ausente mas poderia invadir são contados à parte ("abertos": limitação de dispersão). O
crescimento de b usa a densidade que compete de fato; com banco (germinação g, sobrevivência s) é
log[(1 - g)s + g(1 - d) r / (1 + alfa g N)], com N = ativos + banco e d = fração que emigra (uma
espécie rara perde os emigrantes e não recebe ninguém de volta). Com ambiente flutuante, é a média de
100 passos.

- **M** = fração de sítios monopolizados. É perto de 0 sem evolução **por construção** (piloto:
  0 a 0,02), então "M sobe com a evolução" não é resultado; os resultados são os contrastes entre
  lugares, ambientes e regimes.
- Secundárias: fração de sítios abertos, fração em que b domina, riqueza local e regional, atraso
  da adaptação, e contingência histórica (dissimilaridade no mesmo sítio entre histórias de
  chegada diferentes, sem descontar nada).
- Alternativa descartada no piloto: dissimilaridade entre histórias menos dissimilaridade entre
  repetições da mesma história. A evolução também aumenta a segunda, pela ordem aleatória das
  chegadas, e a diferença esconde o efeito.

## Base comum

50 sítios, 10 espécies com ótimos espalhados em 0 a 100, sigma 10, r_max 5, competição igual entre
todas (alfa 0,01, cerca de 400 indivíduos por sítio), variância fenotípica 20, h2 0, 0,1 e 0,5,
1000 passos, cada sítio fundado por 10 indivíduos de uma espécie sorteada, sem entrada de fora.
As mesmas comunidades passam por todas as células (contrastes pareados).

## Estudo 16: posição na rede

| Fator | Níveis |
|---|---|
| Paisagem | rio, ambiente sorteado; rio, ambiente em gradiente longitudinal; rio com deriva para jusante, ambiente sorteado; rio com 20% de dispersão por terra; implícita (controle) |
| Dispersão | 0,001; 0,01; 0,1 |
| h2 | 0; 0,1; 0,5 |

45 células x 200 comunidades = 9000 simulações. O ambiente sorteado separa o isolamento do
ambiente: no gradiente longitudinal a cabeceira difere nos dois.

- **H16a (P)**: M maior nas cabeceiras que no resto, no rio com ambiente sorteado. "Sim" se o
  IC 95% exclui 0 e a diferença é de pelo menos 0,05 em 4 das 6 células com evolução. "Depende"
  se em 2 ou 3, com os fatores.
- **H16b**: o gradiente longitudinal muda a diferença (contraste pareado com o ambiente sorteado).
- **H16c**: a deriva para jusante aumenta a diferença, porque as cabeceiras recebem menos gente.
- **H16d**: a dispersão por terra a reduz.
- **Controle**: na paisagem implícita, com o mesmo rótulo de cabeceira, a diferença fica abaixo de
  0,03. Se não ficar, a comparação está errada e nada se conclui.
- Mecanismo: M contra o número esperado de imigrantes do sítio, dentro de cada comunidade.

## Estudo 13: dormência

| Fator | Níveis |
|---|---|
| Ambiente | constante; direcional lento (10 unidades em 500 passos); direcional rápido (20 em 500); flutuante (AR(1), DP 5, autocorrelação 0,9) |
| Banco | nenhum; germinação 0,5; germinação 0,2 (sobrevivência 0,9); e dois controles **sem banco**, com a evolução desacelerada na mesma medida (gerações de 1/[1 - (1 - g)s] passos) |
| Dispersão | 0,001; 0,01 |
| h2 | 0; 0,1; 0,5 |

120 células x 100 comunidades = 12000 simulações. Os sítios começam em 0 a 80, para que a mudança
não saia da faixa de ótimos das espécies.

O controle desacelerado é o ponto do desenho. No piloto, sob mudança direcional e h2 = 0,1, M caiu
de 0,36 para 0,09 com o banco **e** para 0,11 só com a evolução mais lenta. Sem o controle,
atribuiríamos à dormência o que é efeito do tempo de geração.

- **H13a (P)**: sob mudança direcional, o banco reduz M em relação a nenhum banco.
- **H13b**: sob flutuação, o banco aumenta M (Wisnoski et al. 2019). O piloto sugere o contrário.
- **H13c**: em ambiente constante, o banco aumenta M (Lin et al. 2024).
- **H13d**: o banco difere do controle desacelerado, ou seja, há efeito próprio da dormência.
- Cada uma vale se o IC 95% exclui 0 e a mudança é de pelo menos 0,05 na maioria das células
  (h2 > 0) do ambiente. Efeito menor que 0,05 é descrito como ausente ou pequeno.
- Persistência: extinções regionais, porque o banco pode reduzir M e ainda assim salvar espécies.

## Estudo 30: extinção de manchas

| Fator | Níveis |
|---|---|
| Frequência por sítio e passo | 0; 0,0001; 0,0003; 0,001; 0,003; 0,01; 0,03 |
| Arranjo | independente; e agrupado (sítios vizinhos juntos) em 0,001, 0,003 e 0,01, com a mesma média |
| Dispersão | 0,001; 0,01; 0,1 |
| h2 | 0; 0,1; 0,5 |

90 células x 100 comunidades = 9000 simulações, em rio com ambiente sorteado.

- **H30a**: M é máxima em frequência intermediária: reabrir o sítio repete a corrida entre
  chegada e adaptação, mas extinção demais não deixa tempo de adaptar. Vale se o máximo cai fora
  dos extremos em pelo menos 95% das reamostragens e supera os dois extremos em 0,05. O piloto
  sugere queda lenta e monótona; então a hipótese pode bem falhar.
- **H30b**: M do sítio aumenta com o tempo desde a última extinção e satura mais cedo com h2 alta.
- **H30c**: extinção agrupada (grupos de sítios próximos no mesmo passo) aumenta M, porque a recolonização demora mais.
- Regional: riqueza gama com e sem evolução ao longo da frequência.

## Estudo 7: rastro nos dados

5 cenários x 2000 comunidades = 10000 simulações, com dispersão, largura de nicho, h2,
heterogeneidade do ambiente e sinal filogenético dos ótimos sorteados de priors:

1. evolução ligada, com chegada e adaptação;
2. sem evolução, competição igual (sorting e limitação de dispersão);
3. sem evolução, competição entre espécies maior que dentro (prioridade **ecológica**);
4. sem evolução, nichos largos (perto do neutro);
5. sem evolução, plasticidade adaptativa: o trait de cada população segue o ambiente do sítio.

Os cenários 3 e 5 são os testes difíceis. A prioridade ecológica também separa composição e
ambiente, e a plasticidade também faz as populações da mesma espécie diferirem entre sítios.

Conjuntos de estatísticas, do mais barato ao mais caro no campo: (a) composição; (b) mais ambiente
e espaço; (c) mais filogenia; (d) mais o trait médio da espécie; (e) mais o trait medido em cada
população. Random forest treinado em 70% das comunidades e avaliado em 30%.

- **H7a**: distinguir 1 de 2, 3, 4 e 5. Detectável se AUC de teste >= 0,80; fraco entre 0,65 e 0,80;
  senão, sem rastro. Relatado para cada conjunto e para cada par.
- **H7b**: prever M do sítio e da paisagem (R2 de teste >= 0,5 é útil).
- **H7c**: o salto está no trait por população (e), não em (a) a (c). Se for assim, a conclusão
  prática é medir variação intraespecífica.
- Em que combinações de h2, dispersão e heterogeneidade o rastro aparece: acerto por faixa.

## Validade (antes de olhar as hipóteses)

- V1: a condição 2 bate com invasão simulada. 20 indivíduos de b tomam o lugar de 20 residentes
  em um sítio, com 200 repetições; concordância de pelo menos 90% no sinal do crescimento, entre
  os sítios em que b está abaixo de 1% e o crescimento previsto dista mais de 0,005 de zero.
- V2: M <= 0,03 sem evolução em toda célula.
- V3: M estável: diferença entre os passos 1000 e 3000 menor que 0,05 nas células centrais de
  ambiente constante. Se falhar, M é relatada como transitória, com a trajetória.
- V4: sensibilidade nas células centrais: sigma 7 e 15, 100 sítios, ramificação 0,1 e 0,6, limiar
  de 1% trocado por 5%.
- Fluxo: piloto novo de cada estudo com sementes próprias, leitura só da validade, ajuste
  registrado, critérios no git, e então a rodada.

## Emendas antes da rodada (2026-12-30)

Feitas depois do primeiro commit deste plano e antes de qualquer rodada completa; os pilotos novos
(sementes próprias) foram lidos só na validade.

1. **O índice foi corrigido.** V1 falhou duas vezes. Na primeira (concordância de 0,81 a 0,99), o
   erro era do teste: os invasores entravam por cima dos residentes, e 20 repetições eram poucas.
   Na segunda (0,88 a 1,00), os erros tinham todos o mesmo sinal: o índice esquecia os invasores
   que emigram. Com o fator (1 - d), V1 passa: 629 sítios, concordância de 0,95 a 1,00 por
   combinação de dispersão e banco, 0,967 no total. Os erros que sobram estão perto do limiar.
2. Entrou o quinto modelo da pergunta 7, a plasticidade adaptativa.
3. Saíram quatro estatísticas da pergunta 7 que precisam de várias visitas ao mesmo sítio.
4. O número de espécies que restam na paisagem é gravado, para os contrastes de persistência.

## Comparação empírica

Descrição, arquivos e licença conferidos nos repositórios, salvo onde dito. Odonata do Capim e os
100 riachos foram baixados em 2026-12-30 (md5 confere) para `data-raw/mono_empirical/`, fora do
git. Até agora foram lidos só a documentação, os cabeçalhos e as contagens de amostra; nenhum valor
de trait, de ambiente ou de abundância.

| Pergunta | Dados | O que têm | O que falta |
|---|---|---|---|
| 7 (principal) | Odonata adultos, bacia do Capim, PA (Calvão et al. 2026, doi:10.5281/zenodo.25292350, CC0) | 49 riachos, medidas morfológicas **por indivíduo**, abundância, coordenadas, três regimes de manejo | ambiente medido além do manejo não consta da descrição; manuscrito submetido |
| 16 (principal) | insetos de tributários pareados (Milesi & Melo 2026, doi:10.1002/oik.12160; dados doi:10.6084/m9.figshare.29314493) | 9 bacias; tributários de 1a e 2a ordem que deságuam em riacho pequeno ou grande; abundância e ambiente | traits; o registro **não declara licença**: pedir aos autores antes de usar |
| 16 (apoio) | insetos de 100 riachos brasileiros, 5 em cada bacia (Siqueira et al. 2020, doi:10.1002/ecy.3014; dados doi:10.5281/zenodo.5650136, CC BY 4.0) | abundância, ambiente local e da bacia, espaço; protocolo igual em 100 riachos finlandeses | traits; posição na rede a derivar das coordenadas |
| 16 (outro grupo) | peixes de 66 riachos do Cerrado, 1a a 3a ordem (doi:10.1002/ece3.6804; dados doi:10.5061/dryad.m63xsj3z7, CC0) | abundância, ambiente | traits por população |
| 7 (outro grupo) | girinos da Mata Atlântica (Jordani et al. 2019, doi:10.1002/ece3.5031; dados doi:10.5061/dryad.n410g85, CC0) | 678 indivíduos, 22 espécies, 43 poças, 8 traits | ambiente e composição talvez em doi:10.5061/dryad.51c59zwd4; correspondência das poças não conferida |
| 13, 30 | nenhum conjunto brasileiro aberto serve | | bancos de ovos sem série nem trait; rio intermitente com só 6 pontos |

- **Descartado: girinos da Amazônia Central** (doi:10.5281/zenodo.24662991). Parecia o melhor, mas
  a morfometria tem 100 populações de 20 espécies em 68 poças com **mediana de 1 indivíduo por
  população** (máximo 6), e só 6 espécies em 5 ou mais poças. Não estima trait por população.
- O desenho de Milesi & Melo é o mais próximo da H16a: compara riachos do **mesmo tamanho** com
  isolamento diferente. Cabeceira contra canal principal mistura isolamento e ambiente.
- **O que se compara**: as mesmas estatísticas nos dados e nas simulações com o desenho amostral dos
  dados (número de sítios, indivíduos medidos, espécies). Pergunta 7: o conjunto (e), com o
  classificador treinado nesse desenho. Pergunta 16: o quanto a composição se afasta da prevista
  pelo ambiente, dentro de cada par de tributários.
- **O que não se conclui**: os dados não provam monopolização. Morfologia não é o ótimo ambiental, o
  ambiente larval não é o do adulto, plasticidade dá o mesmo padrão, e um sítio isolado sem a melhor
  espécie pode ser só limitação de dispersão. O teste é se os dados são **compatíveis** com cada
  modelo.
- **Tamanho real dos dados de Odonata**: 686 machos com riacho identificado (1 rótulo de riacho não
  bate com a tabela de riachos e precisa ser resolvido), 276 populações de 21 espécies, mediana de
  2 indivíduos por população. Com pelo menos 3 indivíduos: 105 populações, e 10 espécies em 3 ou
  mais riachos. As simulações da comparação devem usar essa amostragem, não os 10 indivíduos por
  população da pergunta 7. Não há variável ambiental além do regime de manejo, então o conjunto
  (e) só pode ser calculado contra o regime ou contra um ambiente obtido de outra fonte.
- **Limites dos 100 riachos**: identificação em gênero (um gênero junta espécies com ótimos
  diferentes, o que esconde a troca de espécies), e todos os riachos são muito pequenos; o
  contraste possível é a distância acumulada de fluxo, não cabeceira contra canal principal.
- Critérios da pergunta 7: `dev/criterios-comparacao-empirica.md`, fixados depois da simulação e antes
  de abrir os dados. Os da pergunta 16: `dev/criterios-riachos-pergunta-16.md`.

### Fora do Brasil (busca de 2026-12-30)

Insetos aquáticos servem **só à pergunta 16**, por decisão do usuário; a tabela acima usa Odonata na
pergunta 7, e isso fica como alternativa, não como plano. Conferido nas páginas dos repositórios
e, para Abrego et al. e Dubart et al., também em trechos do artigo. Os dados da
tundra foram baixados em 2026-12-30 (md5 confere) para `data-raw/mono_empirical/`, fora do git; só
nomes de coluna e contagens foram lidos. Os de Green e os de Brans foram baixados no
mesmo dia. O sha-256 dos de Green confere; o zip de Brans chegou já extraído, então o md5 publicado
não pôde ser conferido.

| Pergunta | Dados | O que têm | O que falta |
|---|---|---|---|
| 16 (principal, com Milesi & Melo) | invertebrados de riachos da Sierra Nevada, EUA (Green et al. 2022, doi:10.1002/ecm.1520; dados doi:10.5061/dryad.2fqz612qw, CC0) | 118 pontos em 5 redes independentes (11 a 36 por rede), da cabeceira para baixo, com ambiente local | sítios altos com lagos no meio da rede; posição e ambiente mudam juntos |
| 16 (outro grupo) | peixes de 28 bacias francesas (Henriques-Silva et al. 2018, doi:10.1111/ecog.03908; dados doi:10.5061/dryad.bp31rm7, CC0) | teste da própria hipótese da posição na rede, com réplica de bacias | não são insetos |
| 7 (principal) | plantas da tundra, Kilpisjärvi (Abrego et al. 2025, doi:10.1002/ecy.70174; dados doi:10.5281/zenodo.15280766, CC BY 4.0) | 65 espécies, 325 parcelas, 3 traits medidos **por espécie e parcela** (3 indivíduos), abundância e microclima | parcelas de 1 m2; plasticidade não separada |
| 7 (genética) | cladóceros de 83 comunidades, urbanização na Bélgica (Brans et al. 2017, doi:10.1098/rstb.2016.0030; dados doi:10.5061/dryad.237hs, CC0) | tamanho do corpo por espécie e comunidade, abundância relativa, e **criação comum** de 12 populações de Daphnia magna | genética em uma só espécie |
| 30 | moluscos de Guadalupe (Dubart et al. 2022, doi:10.1111/oik.09157; dados doi:10.5061/dryad.pk0p2ngr0) | 250 sítios, 21 espécies, 17 anos, ambiente; colonização e extinção observadas | só ocorrência, sem trait |
| 30 (insetos) | rios que secam na Europa e América do Sul (Escobar-Camacho et al. 2025, doi:10.1111/gcb.70068; dados doi:10.5061/dryad.n5tb2rc5w, CC0) | 43 metacomunidades, 696 trechos, 2505 amostras, antes e depois da seca | família e gênero; sem trait |
| 13 | zooplâncton dormente e ativo, Chile e Espanha (López-Allendes et al. 2024, doi:10.1111/fwb.14322) | 20 poças, banco e ativos | dados abertos não encontrados; sem evolução |

- **Tamanho real dos dados de Green**: 125 pontos na tabela de espécies e 101 na de ambiente, com 93
  códigos em comum. Os 24 pontos da rede Kern não têm linha de ambiente, e 8 códigos de RLS e YLS
  diferem entre as tabelas (por exemplo, `YLS2_1` e `YLS2_1_3`): resolver com os autores ou pelas
  coordenadas, sem adivinhar. Insetos em gênero ou espécie, Chironomidae sem separar. As redes
  foram amostradas em anos diferentes (2011, 2018 e 2019), então ano e rede se confundem.

- **Tamanho real dos dados de Brans**: 27 espécies, 84 poças (uma, `PL4_GRE`, sem nenhum cladócero), 337
  populações com tamanho médio do corpo, 15 espécies em 5 ou mais poças e 12 em 10 ou mais.
  Ausência está escrita como 0 também na tabela de tamanho: converter para NA antes de qualquer
  conta. Em 2 casos há tamanho sem frequência, e em outros 2 o contrário. A tabela traz só a média, sem
  número de indivíduos nem variância, então `itv_share` exige supor o erro de medida. Criação comum:
  356 linhas, 59 clones, 13 códigos de poça (o artigo fala em 12 populações), 3 tratamentos. O
  ambiente é só a urbanização em sete raios.

## Limites conhecidos

A variância genética é constante (não se esgota com a seleção); a competição não depende do trait,
então não há deslocamento de caráter; os resultados são de um motor de populações, não de
indivíduos. As duas primeiras foram variadas na extensão da pergunta 10 (2zzzt) e entram na
discussão, ou como bloco extra se o resultado central depender delas.
