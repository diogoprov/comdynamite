# Esqueleto da versão 2 do manuscrito: artigo vitrine (JBI, Methods and Tools)

Preparado em 2026-12-07, sobre o pacote na 0.16.0 (DOI 10.5281/zenodo.24947836), e revisto
na mesma data depois da sua orientação:

- manter a introdução atual, com os gaps e o pacote entre o gen3sis e os IBMs;
- mostrar do que o pacote é capaz com um ou dois exemplos de simulação;
- centrar o artigo na integração dos modelos com ABC, que é a grande novidade;
- tirar do texto principal as validações e replicações.

O modelo de referência é o artigo do herodotools na própria JBI (@Nakamura_2023). Não consegui
ler o texto completo: o acesso é pago, e nem a Wiley nem o Consensus o serviram. Por isso a
estrutura abaixo segue o formato usual de artigo de pacote, não a do herodotools. Se quiser
espelhar as seções dele, me passe o PDF.

**Como usar.**
- Cada bloco `[P#]` é um parágrafo a escrever. Os tópicos dizem o que o parágrafo precisa
  conter (afirmação, números, fonte), não como dizer. Não há prosa pronta.
- As chaves `@Key` existem em `paper/references.bib`. `[CITAR: ...]` marca referências que
  ainda não estão no `.bib` e precisam ser conferidas antes de entrar.
- `(texto atual: P#)` aponta o parágrafo de `paper/_body.qmd` que pode ser reaproveitado.

**Orçamento** (limite de 6000 palavras): introdução ≈ 700; o pacote ≈ 1400; exemplo 1
≈ 1500; exemplo 2 ≈ 900; discussão ≈ 1100; total ≈ 5600. Isso deixa folga para as legendas.

---

## Introduction (≈ 700): mantém o esquema atual

**[P1] Processos de montagem.** (texto atual: P1) Arquétipos de metacomunidade, processos em
várias escalas (@leibold2004metacommunity; @leibold2018metacommunity; @Thompson_2020).

**[P2] Duas tradições.** (texto atual: P2)
- IBMs com loci, uma pergunta por vez (@Urban_2009; @Leibold_2019).
- Modelos de tempo profundo, com paisagens que mudam (@Hagen_2021; @Cabral_2019).

**[P3] A lacuna.** (texto atual: P3) Falta um modelo entre os dois:
- muitas espécies, com populações que se adaptam, derivam, trocam genes e especiam, dentro da
  dinâmica ecológica e em tempo ecológico;
- rápido o bastante para ser repetido milhares de vezes;
- **acoplado à inferência a partir de padrões**, que é o gancho para o ABC.

Pacotes de ABC em comunidades já existem (ecolottery, @munoz2018ecolottery; MESS,
@overcast2021unified), mas, no que se sabe, sem evolução de traços dentro da metacomunidade.
⚖ D1: confirmar essa afirmação com uma busca antes de escrevê-la (memória: "no 'the first'
without a systematic search"). Enquadramento: framework modular, no sentido de
@cabral2017mechanistic.

**[P4] Objetivo.** (texto atual: P4, mudar o miolo) Apresentar o pacote e o fluxo de trabalho
que vai da simulação à inferência:
- (i) simular cenários eco-evolutivos;
- (ii) observá-los como num estudo de campo;
- (iii) resumi-los com as mesmas estatísticas dos dados;
- (iv) inferir processos e parâmetros por ABC, sabendo antes o que o desenho do estudo
  permite recuperar.

Anunciar os dois exemplos.

---

## The package (≈ 1400)

### Workflow

**[P5] Visão geral.** Quatro etapas, cada uma com suas funções, todas trocando o objeto
`mc_sim`:

| Etapa | Funções |
|:--|:--|
| simular | `simulate_metacommunity()`, `simulate_evolving_metacommunity()`, `simulate_individuals()` |
| observar | `observe_detection()`, `sample_individuals()` |
| resumir | `summary_stats()`, `population_stats()` |
| inferir | `abc_table()`, `abc_choose()`, `abc_fit()`, `abc_calibrate()`, `abc_sequential()`, `abc_ppc()`, `abc_recovery()`, `abc_cv()` |

**Fig. 1 (nova): diagrama do fluxo.** As quatro etapas, com as funções em cada caixa. Indicar
que a saída das simulações é lida também pelas funções de análise do pacote: comunidade,
filogenia e herodotools (`as_herodotools()`).

**Table 1.** Componentes e funções. Usar a versão atualizada da tabela (no histórico deste
arquivo, commit 5499343c), mas organizada pelas quatro etapas do fluxo.

### Simulating (≈ 600)

**[P6] Motor de populações.** (texto atual: P5) Base @Thompson_2020 e mcomsimr
(@Thompson_mcomsimr): crescimento pelo ajuste ao nicho, competição, dispersão, deriva.

**[P7] Genética quantitativa.** (texto atual: P16, equação L33–35, P20–P22)
- Seleção G(Ω + P)⁻¹d e deriva G/Ne (@Lande_1976; @Lande_1979); uma ou várias características.
- Variância genética constante, ou construída por mutação e erodida por deriva e seleção
  (`mutation_var`, `variance_selection`, inclusive `"sexual"`), ou poucos loci (`loci`).
- Manter curto; os detalhes ficam no site.

**[P8] Especiação e tempo.** (texto atual: P26–P28, condensados)
- Quatro modos de especiação, com especiação prolongada.
- Ambientes que derivam, aquecem, pulsam ou têm ciclo sazonal; dispersão que varia no tempo,
  agora também com especiação; redes de rios (uma frase, ⚖ D3).

**[P9] Motor individual.** Uma ou duas frases:
- `simulate_individuals()` roda o mesmo cenário com indivíduos, loci e reprodução sexuada, e
  devolve o mesmo objeto;
- serve para checar a aproximação por populações num regime de interesse;
- não especia (conferido no código e no help).

⚖ D2: deixar só isso, ou nem isso. Minha recomendação é manter as duas frases. Sem elas, o
leitor que conhece os IBMs pergunta logo pela validade da aproximação.

### Observing and summarising (≈ 300)

**[P10] Observar como no campo.**
- `observe_detection()`: detecção imperfeita.
- `sample_individuals()`: indivíduos medidos por população, com visitas, sessões e erro de
  medida (0.16.0); do motor individual, os próprios indivíduos (`source = "snapshot"`).

**[P11] Estatísticas.**
- `summary_stats()`: diversidade em várias escalas, decaimento com a distância, traço e
  ambiente, estrutura filogenética (com `niche_k` e `niche_dist_cor`).
- `population_stats()`: variação entre e dentro de populações, divergência tipo QST e mudança
  entre censos (`temporal_step`).
- Ponto a destacar: as estatísticas são as mesmas para simulação e dados.

### Inferring (≈ 500): a parte central

**[P12] ABC com random forests.** (texto atual: P29)
- Tabela de referência com `abc_table()`.
- Escolha de modelo (@Pudlo_2016) e estimação (@Raynal_2019).
- Por que random forests: lidam com muitas estatísticas correlacionadas, sem escolher
  tolerância.

**[P13] Antes dos dados: o que o desenho permite recuperar.**
- `abc_recovery()`: pseudo-observações com verdade conhecida.
- `abc_cv()`: validação cruzada no espaço.
- O argumento do artigo: rodar a recuperação no desenho do estudo antes de interpretar
  parâmetros (hoje está nas limitações, P72; aqui vira recomendação de uso).

**[P14] Depois dos dados: calibrar, refinar, checar.**
- `abc_calibrate()`: intervalos recalibrados em simulações fora do ajuste
  [CITAR: Rodrigues et al. 2018; conferir no help de `abc_calibrate()`].
- `abc_sequential()`: rodadas que estreitam um prior largo em torno de uma observação
  [CITAR: Dinh et al. 2025; conferir no help de `abc_sequential()`].
- `abc_ppc()`: ajuste em estatísticas deixadas de fora.

### Validation (≈ 100)

**[P15] Uma frase ou duas, sem resultados no texto.**
- O motor foi checado contra expectativas analíticas e pela replicação de modelos publicados
  (@Thompson_2020; @Hajian_2026; @Urban_2009; @Leibold_2019; McPeek et al. 2024
  [CITAR: doi 10.1098/rstb.2023.0126]), com critérios fixados antes de rodar.
- Os resultados ficam numa Tabela S1 e nos artigos do site.
- ⚖ D4: Table 2 atual e nesting map para o Supporting Information, ou só links. Minha
  recomendação: Tabela S1 curta, porque o revisor vai perguntar.

---

## Example 1. What can community data tell about evolution? (≈ 1500)

Simulação com verdade conhecida: mostra o simulador e, em seguida, o ABC sobre a própria
simulação. Junta a ilustração atual (P62–P63, Fig. 4) e a recuperação de G (P32, P60).

**[P16] Cenário.** (texto atual: P62) Uma espécie num gradiente 20 × 20, nicho de largura 12:
- carga de adaptação conforme a emigração: 0,002, 0,51 e 0,66;
- carga assimétrica: 0,80 acima da média, 0,26 abaixo;
- populações sumidouro numa ponta;
- amplitude de 336 para 386 sítios.

Mostra o que o simulador produz e liga com biogeografia (nicho observado ≠ nicho da
espécie).

**[P17] Aquecimento e resgate.** (texto atual: P63) Com aquecimento de 0,15 por passo:
- G = 0 e 1: colapso para 17% e 23% dos sítios;
- G = 4: resgate (82% → 98%);
- G = 16: mantém todos os sítios;
- 33% dos sítios fora da amplitude potencial ancestral, contra 3%.

São corridas únicas e ilustram mecanismos. **Fig. 2** = Fig. 4 atual.

⚖ D5: os dois parágrafos acima custam cerca de 450 palavras. Se faltar espaço, manter só o
aquecimento, que conversa com a pergunta do ABC.

**[P18] A pergunta inversa.** Dado um levantamento, dá para recuperar G, a deriva e a
dispersão? (texto atual: P32)
- Oito espécies, grade 10 × 10, seis parâmetros com prior uniforme.
- Ambiente estático ou com aquecimento.
- Três visões dos dados: só abundâncias; mais o traço médio por espécie; mais as médias por
  população.
- Critério fixado antes: R² ≥ 0,5 e cobertura de 90% entre 85 e 95%.

**[P19] O que se recupera.** (texto atual: P60)
- Só com abundâncias: log G com R² 0,71 (estático) e 0,63 (aquecimento).
- Com o traço médio: 0,95 e 0,93.
- Dispersão e competição: R² ≥ 0,91. Largura de nicho: 0,54–0,69.
- Ne e V_E não se recuperam (R² ≤ 0,45).
- Ressalvas do texto atual: ótimos ancestrais conhecidos (limite superior); só o modelo
  verdadeiro foi testado.

**[P20] Reparametrizar: perguntar pela intensidade da deriva, não por Ne.**
(`data-raw/abc_g_ne.R`, conferido no `.rds`)
- G/(Ne/N): R² 0,92–0,96.
- Resposta à seleção: 0,89–0,94.
- Ne/N sozinho: 0,29–0,61; o Ne/N calculado das estimativas nunca foi melhor.
- Ressalva: com mutação, V_m/Ne teve 0,76–0,88.
- Mensagem de uso: escolher parâmetros que os dados informam.

**[P21] O que um desenho de campo acrescenta.** (`population_stats()`;
`data-raw/abc_identifiability.R`, `abc_temporal_drift.R`)
- Medir indivíduos torna V_E recuperável: R² 0,72–0,96, contra 0,15–0,45.
- Ne/N passa de 0,08–0,33 para 0,34–0,61.
- Mais populações amostradas vale mais que mais indivíduos por população.
- Dez censos seguidos sobem o R² de Ne/N em no máximo 0,07.
- Isso é o guia de amostragem do `vignette("abc")`.
- **Fig. 3 (nova):** R² por parâmetro e por visão dos dados. Precisa ser feita a partir dos
  `.rds`.

**[P22] Calibrar e refinar.** (`data-raw/abc_recalibration.R`, `abc_sequential.R`,
`abc_sequential_diagnostics.R`)
- `abc_calibrate()`: cobertura dentro de 2 EP em 15 de 20 casos, contra 2 de 20; intervalos
  até 30% mais estreitos; ressalva dos 87% com uma estatística e folhas pequenas.
- `abc_sequential()`: intervalos 27% mais estreitos para dispersão e 19% para largura de
  nicho; não estreita parâmetros pouco informados; cobertura 0,85 com poucas simulações
  efetivas.
- Conferir se esses testes usaram o mesmo cenário do P18. Se não usaram, apresentar como
  estudos à parte, com remissão aos scripts.

---

## Example 2. An empirical metacommunity (≈ 900)

⚖ D6: qual conjunto de dados.
- **(a) Brie, 135 lagoas, 11 espécies** (@Jeliazkov_2014; @Jeliazkov_2020): o que o texto
  atual usa (P34, P67).
- **(b) `anurans`, 40 lagoas urbanas**: o dataset do pacote, com pool regional citável pelo
  GBIF (10.15468/dl.g4gz8u). Tem a análise mais completa no `vignette("abc")`: escolha de
  modelo, posterior, ajuste, validação cruzada no espaço e planejamento de estudo de campo.
  Tem também os testes de explicações alternativas (`seed_mean`, filtro conservado na
  filogenia).

Recomendação: (b). É o exemplo que mostra o fluxo inteiro e que o leitor pode rodar com
dados que vêm no pacote. A desvantagem é que os números precisam ser tirados do vignette e
conferidos, e o texto atual de (a) não se aproveita.

Estrutura (vale para os dois):

**[P23] Dados e modelos concorrentes.**
- Neutro, nicho fixo e nicho que evolui; com ou sem competição (em (b)).
- Priors compartilhados; detecção imperfeita.

**[P24] Antes dos dados.** Confusão entre modelos e recuperação nas pseudo-observações.
- Em (a): neutro quase nunca confundido (<1%); nicho fixo e nicho que evolui confundidos em
  30% e 42%; G não recuperado (R² 0,26).

**[P25] Escolha de modelo e posterior.**
- Em (a): nicho fixo com probabilidade posterior de 0,64; emigração por volta de 0,002 por
  passo.

**[P26] Ajuste e o que ele sugere.**
- Em (a): 12 de 13 estatísticas reproduzidas; o decaimento com a distância não (p 0,02 e
  0,08). Isso sugere um processo espacial que o gradiente não captura.
- Em (b): incluir também o desajuste do MPD padronizado e os dois testes posteriores.

**[P27] O que o exemplo mostra.** Um único levantamento rejeita a neutralidade, mas não diz
se os nichos evoluem, como a recuperação já antecipava. Isso fecha o argumento de P13.

---

## Discussion (≈ 1100)

**[P28] O que o pacote permite.** Do cenário à inferência no mesmo objeto. Comparar com:
- ecolottery (@munoz2018ecolottery) e MESS (@overcast2021unified): ABC em comunidades, sem
  evolução de traços;
- gen3sis (@Hagen_2021): tempo profundo;
- HMSC (@ovaskainen2017community): modelo estatístico, não mecanístico;
- herodotools (@Nakamura_2023): história biogeográfica a partir de filogenias, que o
  comdynamite alimenta.

Escopo restrito, sem "the first".

**[P29] Consequência para biogeografia.** (texto atual: P70) O nicho observado na amplitude
não é o nicho da espécie (sumidouros, adaptação local); simulação com verdade conhecida para
testar métodos de distribuição.

**[P30] Desenho antes da coleta.** Recomendação prática que sai dos dois exemplos:
- rodar `abc_recovery()` no desenho do estudo antes de interpretar parâmetros;
- medir indivíduos em muitas populações;
- perguntar por G/Ne, não por Ne.

**[P31] Limitações.** (texto atual: P72, revisado)
- tempo ecológico em paisagens estáticas (deixa o tempo profundo para gen3sis e BioGEEM,
  @Cabral_2019);
- o motor de populações aproxima a genética. Uma frase: ele reproduziu as assinaturas
  qualitativas dos IBMs, mas a persistência no modelo de Leibold só com o motor individual
  (remissão à Tabela S1);
- identificabilidade depende do desenho;
- os exemplos testam só o modelo verdadeiro (o problema de especificação errada fica em
  aberto);
- a ilustração usa corridas únicas.

**[P32] Síntese e perspectivas.** (texto atual: P73)

---

## Supporting Information (proposta)

- **Tabela S1:** a Table 2 atual, atualizada com os dois motores (conteúdo no commit 5499343c
  deste arquivo).
- **Fig. S1:** nesting map (`vignettes/articles/nesting_map.png`, já atualizado no pacote).
- Links para os artigos do site, um por replicação.

## Statements e metadados

- `_data.qmd`: citar a 0.16.0 (DOI 10.5281/zenodo.24947836).
- `_ai.qmd` (AIdIT): refletir o uso real. Texto em inglês seu; a IA fez o mapa, o esqueleto,
  a conferência de números, as simulações e os artigos do pacote.
- Figuras a fazer em `paper/figures.R`: Fig. 1 (fluxo), Fig. 3 (recuperação por visão dos
  dados); Fig. 2 = Fig. 4 atual. A Fig. 3 atual (replicações) sai do texto.

## Decisões em aberto

| | Decisão | Recomendação |
|:--|:--|:--|
| D1 | Afirmar que nenhum pacote de ABC em comunidades tem evolução de traços | Só depois de uma busca sistemática; senão, escopo restrito |
| D2 | Motor individual no texto | Duas frases em P9 |
| D3 | Redes de rios | Uma frase em P8, ou fora |
| D4 | Validação e replicações | Tabela S1 e nesting map no SI; uma ou duas frases no texto |
| D5 | Tamanho da parte de simulação do exemplo 1 | Manter o aquecimento; cortar a carga assimétrica se faltar espaço |
| D6 | Dados do exemplo 2 | `anurans` (dataset do pacote, fluxo completo no vignette) |

## Fora do texto

- Replicações em detalhe.
- Blocos I e K (trófico, dormência, Guariento, `trait_change()`, `wright()`, urbanização,
  gradientes de seleção, PROCEED).
- Piloto de NPE, canalização, `natal_site`.
- Blocos espaciais em `abc_cv()`, que deram resultado negativo.
- Trabalho para a rOpenSci.
