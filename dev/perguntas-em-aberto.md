# Perguntas em aberto que a maquinaria do comdynamite consegue abordar

Segunda versão, de 2026-12-24. A primeira versão, do mesmo dia, foi feita a partir de títulos e
resumos, e o ranqueamento era só julgamento meu. Esta versão refaz a revisão com busca
sistemática nos conectores Undermind e OpenAlex. Para cada pergunta aponta de 1 a 3 trabalhos
que a enunciam como lacuna, sempre que possível com trecho do texto completo. O ranqueamento usa
métricas de publicação do OpenAlex. As consultas, na íntegra, estão em
[`perguntas-em-aberto-consultas.md`](perguntas-em-aberto-consultas.md).

Atualizada em 2026-12-25 com o que foi implementado para a pergunta 27 (#331, #332, #334, #335 e
#337). A seção [Checklist do ecólogo virtual](#checklist-do-ecólogo-virtual), no fim, junta o
estado de cada frente numa lista de trabalho: o que já existe no pacote, o que falta nele e o que
falta fazer com ele.

O fio comum vem de Ovaskainen, Rybicki & Abrego (2019): processos diferentes podem gerar o
mesmo padrão, então dados observacionais sozinhos não dão inferência causal indiscutível.
Simular com a verdade conhecida, observar como um ecólogo observaria e inferir de volta é
exatamente o que o pacote faz em cadeia:
`simulate_*` → `observe_detection()` / `sample_individuals()` → `summary_stats()` →
`abc_*` / testes filogenéticos.

---

## Métodos

### Levantamento

Fiz uma busca por tema (os 10 temas da primeira versão), em dois conectores, em 2026-12-24.
Numa segunda rodada, no mesmo dia, acrescentei o tema 11 (resgate evolutivo e resgate da
comunidade), para reformular a pergunta 27.

- **Undermind**, `launch_deep_search`, no workspace "DAMOCLES paper (comdynamite)". Cada
  busca recebeu um objetivo em inglês que descreve o tema e pede, de preferência, trabalhos que
  enunciem as perguntas como lacunas. O Undermind segue citações até estimar que restam poucos
  trabalhos relevantes por achar. Depois lê os textos completos disponíveis e escreve um
  relatório. Os trechos citados abaixo saíram de `ask_references`, que lê o texto completo de
  cada artigo e devolve o trecho literal com a seção ou a página.
- **OpenAlex**, um OQL por tema. Os termos foram testados com `keyword_search` e
  `search_works(preview = TRUE)`. A consulta foi restrita a artigos e revisões de 2015 a 2025.
  Com esse conjunto calculei as métricas da tabela abaixo (`calculate_works`) e as revistas mais
  frequentes (`group_works` por fonte).
- **Risco de ser furado**: uma consulta `search_works` por pergunta, sem filtro de ano. Li
  títulos e resumos da amostra e conferi com os relatórios do Undermind. A contagem de
  trabalhos "diretos", isto é, que testam a mesma pergunta por simulação, é uma leitura minha.

| Tema | Busca no Undermind | Relevantes (Undermind) | Trabalhos no OQL (2015–2025) |
|---|---|---|---|
| 1 | T1 inferring metacommunity processes from patterns | 32 | 97 |
| 2 | T2 imperfect detection and community inference | 99 | 142 |
| 3 | T3 evolving metacommunities and monopolization | 148 | 248 |
| 4 | T4 dormancy storage effect and metacommunities | 139 | 153 |
| 5 | T5 dendritic river network metacommunities | 269 | 205 |
| 6 | T6 phylogenetic and functional structure as evidence of assembly | 112 | 105 |
| 7 | T7 speciation in spatial eco-evolutionary community models | 187 | 127 |
| 8 | T8 multitrophic metacommunities and trophic dispersal scales | 185 | 126 |
| 9 | T9 urban eco-evolution and community trait filtering | 175 | 172 |
| 10 | T10 simulation-based inference for community and metacommunity models | 65 | 330 |
| 11 | T11 evolutionary and community rescue in metacommunities | 160 | 83 |

"Relevantes" conta os trabalhos acima do limiar de relevância do próprio Undermind.

### Grau de respaldo de cada pergunta

- **Forte:** pelo menos um trabalho diz, no texto completo, que a pergunta está em aberto. A
  frase é citada.
- **Moderado:** o texto completo trata o problema, mas não o enuncia como lacuna nessa forma, ou
  a lacuna só aparece num resumo.
- **Sem respaldo encontrado:** nenhum trabalho lido enuncia a lacuna. Às vezes só o relatório
  sintético do Undermind aponta a falta, e isso não basta. Essas perguntas saem do ranqueamento.

### Notas: o que é dado e o que é julgamento

Escore = R × (6 − K) / E, a mesma fórmula da primeira versão. Ela ainda faz sentido: premia
retorno alto e penaliza risco e esforço. O que mudou foi a origem de cada nota.

- **R (retorno, 1 a 5), por tema.**
  - *Dado:* quatro métricas do OpenAlex para o conjunto do OQL: tendência de publicações por ano
    (regressão log-linear dos totais anuais de 2015 a 2025); citações medianas dos trabalhos de
    2020 a 2024; FWCI mediano (impacto normalizado por campo e ano) de 2020 a 2024; e fração de
    trabalhos de 2020 a 2024 entre os 10% mais citados do campo. Ordenei os 10 temas em cada
    métrica (1 = menor), tirei a média dos postos e reescalei de forma linear para 1 a 5
    (R_dado = 1 + 4 × (posto médio − 2,5) / 6,75, arredondado).
  - *Julgamento:* ajuste de −1 a +1 pela revista. Somei +1 quando duas das três revistas mais
    frequentes estão entre Ecol. Lett., Am. Nat., Ecology, PNAS e as de alto alcance. Subtraí 1
    quando a primeira revista é especializada ou de outra área, o que indica que o OQL pegou
    outra comunidade de leitores.
  - Todas as perguntas de um tema recebem o mesmo R. A pergunta 30 recebe o R do tema 3 e a 31,
    o do tema 1.
- **K (risco, 1 a 5).** Segue a definição pedida: chance de ser furado mais o que falta
  implementar.
  - *Dado com leitura minha:* número de trabalhos diretos achados (0 → 1; 1 → 2; 2 ou 3 → 3;
    4 ou mais → 4).
  - *Código:* +1 quando falta no pacote uma peça de que a pergunta depende.
  - Diferente da primeira versão, K **não** inclui mais o risco de o resultado ser nulo ou não
    identificável. Aponto esse risco na observação quando ele é grande.
- **E (esforço, 1 a 5), conferido no código.**
  - 1: a função e um script de estudo em `data-raw/` já existem.
  - 2: as funções existem; falta escrever o experimento.
  - 3: falta um argumento ou uma função pequena, ou a computação é cara (simulação individual,
    especiação endógena).
  - 4: módulo novo.
  - 5: depende de ferramenta externa ao pacote.

### Métricas por tema (OpenAlex, artigos e revisões, 2015–2025)

| Tema | Tendência (%/ano) | Razão 2021–25 / 2015–19 | Citações medianas (2020–24) | FWCI mediano (2020–24) | % no top 10% (2020–24) | Posto médio | R_dado | Revistas mais frequentes | Ajuste | R |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | −0,4 | 0,88 | 13,5 | 1,81 | 29,4 | 6,00 | 3 | Ecology, Global Ecol. Biogeogr., Oikos | 0 | 3 |
| 2 | +5,2 | 1,51 | 17 | 1,45 | 35,9 | 7,75 | 4 | Ecol. Evol., Methods Ecol. Evol., Divers. Distrib. | 0 | 4 |
| 3 | +8,4 | 1,75 | 12 | 1,20 | 18,7 | 5,25 | 3 | Ecol. Lett., Am. Nat., J. Theor. Biol. | +1 | 4 |
| 4 | +2,6 | 1,23 | 9 | 0,85 | 18,2 | 3,00 | 1 | Ecol. Lett., Ecology, Am. Nat. | +1 | 2 |
| 5 | +4,1 | 1,28 | 23 | 1,85 | 38,0 | 9,25 | 5 | Freshw. Biol., Sci. Total Environ., Water Resour. Res. | −1 | 4 |
| 6 | +3,1 | 1,38 | 14 | 1,53 | 26,5 | 6,50 | 3 | J. Biogeogr., Ecography, J. Veg. Sci. | 0 | 3 |
| 7 | +1,8 | 1,15 | 18 | 1,65 | 35,6 | 7,12 | 4 | J. Biogeogr., Mol. Ecol., J. Ecol. | 0 | 4 |
| 8 | +1,8 | 1,00 | 12,5 | 1,26 | 17,7 | 3,62 | 2 | Ecology, Ecol. Lett., Ecol. Model. | +1 | 3 |
| 9 | +15,9 | 2,31 | 7 | 0,75 | 18,3 | 4,00 | 2 | Sustainability, J. Ecol., Glob. Change Biol. | −1 | 1 |
| 10 | −2,8 | 0,83 | 13 | 0,99 | 15,7 | 2,50 | 1 | Mol. Ecol., J. Biogeogr., Mol. Phylogenet. Evol. | 0 | 1 |
| 11 | +6,8 | 1,57 | 13 | 0,96 | 19,0 | 5,88 | 3 | Proc. R. Soc. B, PNAS, Oikos | 0 | 3 |

Cuidados na leitura:

- O tema 9 é o que mais cresce. As citações e o FWCI baixos vêm em parte de trabalhos recentes e
  do ruído de planejamento urbano que o OQL captura.
- O tema 10 é dominado por ABC de genética de populações e filogeografia. A ABC aplicada a
  modelos de comunidade é uma fração pequena, então o R do tema subestima o público de métodos.
- As citações medianas não corrigem pelo ano; o FWCI corrige.
- O tema 11 entrou depois, numa segunda rodada do mesmo dia. Para não mexer nos postos dos dez
  primeiros temas, calculei o posto dele contra os dez, como se fosse um 11.º colocado em cada
  métrica, e usei a mesma conversão para R_dado.

---

## 1. Inferência de processos de metacomunidade a partir de padrões

**Contexto.** Thompson et al. (2020) reduziram a dinâmica de metacomunidades a três
processos: resposta densidade-independente ao ambiente, interações densidade-dependentes e
dispersão. Guzman et al. (2022) usaram uma abordagem de "ecólogo virtual" e concluíram que
incluir a mudança temporal em vários padrões de biodiversidade melhora a inferência desses
processos. Leibold et al. (2022) argumentam que as métricas globais (alfa, beta e gama
médias; partição em espaço e ambiente) escondem a variação entre sítios e espécies na
contribuição para a estrutura. Overcast et al. (2021) e van der Plas et al. (2015) inferem
processos de montagem com simulação e aprendizado de máquina ou ABC.

**Perguntas.**

1. Que conjunto mínimo de estatísticas resumo torna identificáveis a largura de nicho, a
   força da competição e a taxa de dispersão? Até que ponto séries temporais curtas (5 a 10
   amostragens) bastam?
   - `simulate_metacommunity()`, `env_space_time()`, `summary_stats()`, `abc_table()`,
     `abc_importance()`, `abc_recovery()`, `abc_cv()`. O fluxo de
     `data-raw/abc_identifiability.R` é o protótipo.
   - **Respaldo forte.** Thompson et al. (2020, *Caveats and future directions*) propõem o
     ecólogo virtual para "discern which analytical approaches and metrics are best for
     distinguishing the underlying processes". Overcast et al. (2021, §3.4): "ecological strength
     (sE) was the most difficult parameter to estimate". van der Plas et al. (2015, p. 1512):
     "using additional characteristics of communities or species pools (e.g., community turnover;
     phylogenetic data) … might lead to additional insights".
   - Já atacada em parte: Guzman et al. (2022) mostraram até 59% de ganho com estatísticas
     temporais; Huang, Zelený & Chang-Yang (2023); Overcast et al. (2021).
2. As estatísticas por sítio e por espécie (a "estrutura interna" de Leibold et al. 2022)
   aumentam o poder de recuperar parâmetros em relação às médias globais?
   - `summary_stats(internal = TRUE)` (#339), `abc_importance()`, `data-raw/abc_internal.R`.
   - **Respondida em 2026-12-29 (ROADMAP, 2zzzm): não, neste desenho.** O R² sobe no máximo
     0,009 (largura de nicho), contra o critério de 0,05.
     Já os coeficientes de modelos simples ajustados a cada simulação (GLM de nicho, momentos de
     interação, partição de variação) ajudam nicho, dispersão e, com 100 sítios ou mais,
     competição (ROADMAP, 2zzzn).
   - **Respaldo forte.** Leibold et al. (2022; trecho do preprint lido pelo Undermind, p. 12):
     "we leave a more extensive and systematic evaluation of the model's components … for future
     work". Na p. 20, sobre a parte temporal: "the limitations and challenges of such analyses
     are not yet clear".
3. Qual o custo, em viés e cobertura, de inferir com um modelo errado? Por exemplo, simular
   com competição assimétrica e ajustar com simétrica.
   - `abc_ppc()`, `abc_diagnose()`, `run_scenarios()`.
   - **Respaldo forte.** Leibold et al. (2022, preprint, p. 18): mecanismos mais realistas
     "will weaken associations between pattern and process or create biases". van der Plas et
     al. (2015, p. 1512): "While we assumed that different processes act additively upon
     community assembly, in real life, different processes might interact (e.g., through
     priority effects), which merits further study." Overcast et al. (2021, §4.1): estrutura
     populacional críptica "could bias MESS inference to prefer non-neutral models".
31. **(Nova.)** Quando abundância e composição não separam filtragem ambiental de competição, a
    variância intraespecífica de traits separa?
    - `simulate_individuals()`, `sample_individuals()`, `trait_flex()`, `tstats()`,
      `abc_fit()`; todas exportadas, conferido no `NAMESPACE`.
    - **Respaldo forte.** Overcast et al. (2021, §3.1): "Filtering and competition models were
      largely indistinguishable in terms of abundance and genetic diversity". Na Discussão:
      "the variance in local traits is necessary to distinguish between them". O trabalho deles
      é espacialmente implícito e neutro na dispersão. A pergunta nova põe isso numa
      metacomunidade espacial com dados individuais.
    - Diretos: Overcast et al. (2021); Botta-Dukát & Czúcz (2015), com simulação individual e
      índices funcionais.

## 2. Detecção imperfeita e o que ela faz com a inferência

**Contexto.** Guillera-Arroita (2017) revisa como a detecção imperfeita afeta modelos de
distribuição, dinâmica de área e comunidades. Si et al. (2018) mostram que ela também afeta
estimativas de estrutura funcional e filogenética. Sólymos et al. (2018) mostram que a
detectabilidade tem sinal filogenético. Royle & Nichols (2003) e Kendall, Nichols & Hines (1997)
dão a base para visitas repetidas e emigração temporária.

**Perguntas.**

4. A detecção imperfeita desloca os SES de MPD e MNTD na mesma direção que a filtragem
   ambiental, ou seja, cria agrupamento filogenético espúrio? E quando a detectabilidade
   tem sinal filogenético?
   - `phylo_probabilities()` (#322, já implementada) com `observe_detection()`,
     `summary_stats()`, `pcps_test()`, `node_test()`.
   - **Respondida em 2026-12-30 (ROADMAP, 2zzzp), numa só intensidade de variação.** A detecção
     imperfeita sozinha não cria agrupamento. Com sinal filogenético na detectabilidade, cria, mas
     só com pouco esforço (rejeição de até 0,24, contra 0,05 nominal), e o critério fixado antes
     não foi cumprido. Embaralhar espécies de ocorrência parecida corrige
     (variante do modelo nulo 1a de Hardy 2008). À parte: o teste t do SES entre sítios é inflado
     porque os sítios compartilham espécies (2zzzq).
   - **Respaldo forte.** Wang et al. (2025, Introdução): os métodos atuais "treat both detected
     and undetected species as randomly distributed, potentially misrepresenting true diversity
     patterns when non-detection is non-random with respect to species traits or phylogenetic
     relatedness". Ma & Tu (2022, Discussão): "leaving the selection process inferred based on
     phylogenetic signals untapped". A direção do viés está em aberto: Si et al. (2018, resumo)
     acham comunidades observadas mais agrupadas; Richter et al. (2021) acham a diversidade
     filogenética e funcional superestimada.
   - Direto parcial: Frishkoff, de Valpine & M'Gonigle (2017) corrigem a detecção num modelo de
     ocupação filogenético, mas não testam o viés dos SES.
5. Quantas visitas por sítio são necessárias para que a ABC recupere os parâmetros de
   montagem sem modelar a detecção explicitamente? E quando vale modelá-la?
   - `observe_detection(record = "visits")`, `abc_recovery()`, `data-raw/abc_visits.R`.
   - **Respondida em 2026-12-29 (ROADMAP, 2zzzm), com detecção igual entre espécies.** Sem
     modelar a detecção, uma visita basta para competição e sinal filogenético (este no limite
     do critério), sete para a dispersão, e nem dez para a largura de nicho. Com ela no modelo, uma visita basta para
     todos. Falta: detecção variável entre espécies.
   - **Respaldo moderado.** A lacuna sobre o número de visitas está enunciada, mas para
     estimativas de diversidade, não para a ABC. Wang et al. (2025): "In communities with low
     average detection probability … bias persisted (20%) even after seven replicates" e "the
     optimal replication effort varies according to community characteristics". Hogg, Wang &
     Stone (2021): "species with a low probability of detection (p = 0.25) may require R = 7 or
     more survey replications".
6. A emigração temporária (disponibilidade < 1) é distinguível da dormência nos dados de
   presença?
   - **Sem respaldo encontrado.** Nenhum trabalho lido enuncia essa lacuna. Valente,
     Hutchinson & Betts (2017) separam emigração temporária de colonização e extinção, não de
     dormência; Holyoak, Caspi & Redosh (2020, texto completo) não tocam no assunto. A falta só
     aparece no relatório sintético do Undermind. Kéry & Gregg (2004) tratam o problema no nível
     de população.

## 3. Evolução e montagem de comunidades no espaço

**Contexto.** Urban et al. (2008) propuseram a metacomunidade evolutiva. Urban & De Meester
(2009) mostraram que a adaptação local reforça efeitos de prioridade ("monopolização"), e
De Meester et al. (2016) revisam essa ideia. Vanoverbeke, Urban & De Meester (2015)
descrevem a montagem como uma corrida entre imigração e adaptação. Leibold et al. (2019)
mostram que a evolução local de nicho pode gerar neutralidade regional, e Leibold et al.
(2022, Annu. Rev.) estendem o argumento a várias escalas espaciais. Hart, Turcotte & Levine
(2019) e Yamamichi, Gibbs & Levine (2022) tratam do efeito da evolução rápida na coexistência.
Thompson & Fronhofer (2019) estudam o conflito entre adaptação e dispersão sob mudança
ambiental.

**Perguntas.**

7. Em que combinações de herdabilidade, dispersão e heterogeneidade ambiental a
   monopolização deixa um rastro detectável nos dados de comunidade, como a beta diversidade
   e a estrutura filogenética?
   - `simulate_evolving_metacommunity()`, `evolution_control()`, `genetic_matrices()`,
     `phylo_beta()`, `summary_stats()`.
   - **Respaldo forte.** Leibold et al. (2022, Annu. Rev., Conclusões, p. 319): "The next step
     will require evaluating the contribution of evolution based on field-collected data within
     a metacommunity context".
   - Direto: Pantel & Hermann (2026) detectam dinâmica eco-evolutiva em dados de comunidade
     com modelos conjuntos de distribuição (15 espécies, 50 manchas). Acham que a importância
     estimada da evolução cai quando a dispersão e a herdabilidade sobem, ou seja, a evolução
     rápida pode deixar menos rastro. Eles não testam a monopolização.
   - **Respondida em 2026-12-30 (ROADMAP, 2zzzu), em condições ideais: sim.** AUC de 0,95 só com
     composição e 1,00 com o trait por população. O que se reconhece é a evolução, não a
     monopolização em si. Falta testar com o desenho amostral de dados reais.
8. A ABC consegue distinguir "neutralidade regional evoluída" (Leibold et al. 2019) de
   neutralidade verdadeira, usando só dados de ocorrência e de traits?
   - `abc_choose()`, `abc_cv()`, `drift_test()`, `niche_correlation()`.
   - **Respaldo forte.** O próprio Leibold et al. (2019) diz nos Resultados que os dois
     processos "cannot be separated by this method without also looking at trait variation"; e
     na Discussão: "Unfortunately we know of no studies that have examined such patterns in
     sufficient detail". Nenhum trabalho direto achado.
   - Risco de resultado nulo alto (não entra no K): é provável que seja pouco identificável.
9. Sob mudança ambiental direcional, como evolução e dispersão interagem para evitar
   extinções quando várias espécies evoluem ao mesmo tempo?
   - `env_over_time()`, `simulate_evolving_metacommunity()`, `maladaptation()`,
     `persistence()`, `population_shifts()`.
   - **Respaldo moderado; já atacada.** Thompson & Fronhofer (2019) fizeram o essencial com
     muitas espécies. Fielding & Pantel (2020) e outros dois trabalhos listados no anexo
     estendem o tema. São quatro ou mais trabalhos diretos.
10. A evolução rápida estabiliza ou desestabiliza a coexistência? Medir isso com a
    decomposição de Ellner et al. (2019) em vez de só contar espécies.
    - `coexistence_mechanisms()` (#321, já implementada; aceita runs com `evolution`),
      `simulate_evolving_metacommunity()` com e sem evolução.
    - **Respaldo forte.** Yamamichi, Gibbs & Levine (2022, *Future directions*): "resolving its
      role in more complex communities … is an important next step" e "It may be possible to
      integrate these theories to quantify the relative importance of ecological and
      evolutionary processes within individual coexistence mechanisms."
    - Os trabalhos achados são com duas espécies e sem espaço (Yamamichi et al. 2022; Morita &
      Yamamichi 2024). Nenhum direto com várias espécies numa metacomunidade.
    - **Respondida em 2026-12-30 (ROADMAP, 2zzzs): desestabiliza, quando a competição não depende
      dos traits.** A taxa média de invasão cai nos 94 casos válidos, por causa da evolução dos
      residentes; a invasão mútua só se perde quando a competição entre espécies é igual à
      intraespecífica.
    - **Extensões, 2026-12-30 (ROADMAP, 2zzzt):** a resposta se mantém com competição que depende dos
      traits e os seleciona, e com deriva e variância genética dinâmica. O critério que confere se
      houve deslocamento de caracteres não foi cumprido, em parte pela perda de espécies. Falta
      a estocasticidade demográfica do invasor raro.
13. A dormência, ao tamponar a seleção, desacelera a adaptação local e com isso enfraquece
    a monopolização?
    - `dormancy_control()` com `evolution_control()` em `simulate_metacommunity()`; o banco
      guarda o próprio estado genético (`R/dynamics.R`, documentação de `dormancy`).
    - **Respaldo forte, com previsão explícita.** Wisnoski, Leibold & Lennon (2019, Tabela 2):
      "In directionally changing environments, dormancy will inhibit community monopolization by
      imposing high dormancy load; in fluctuating environments, dormancy will facilitate
      monopolization via genetic storage effects." Leibold et al. (2022, Annu. Rev., p. 317):
      os bancos "can provide high genetic variation for adaptation but also swamp newly
      developing adaptations".
    - Direto: Lin et al. (2024, preprint) acharam que os bancos *reforçam* a monopolização,
      ao contrário da hipótese original. Ninguém testou o caso direcional da previsão de
      Wisnoski et al.; é por aí que a pergunta deve ser reformulada.
    - **Respondida em 2026-12-30 (ROADMAP, 2zzzu): sim, sob mudança direcional**, quase toda pela
      evolução mais lenta. O banco também não facilita a monopolização sob flutuação.
30. **(Nova.)** Como a frequência de extinção de manchas (perturbação) altera a montagem
    evolutiva da comunidade?
    - `simulate_metacommunity(disturbance = , disturbance_sensitivity = , evolution =
      evolution_control())` ou `simulate_evolving_metacommunity(disturbance = )`. Conferido no
      código: `R/dynamics.R`, parâmetros `disturbance` e `disturbance_sensitivity`, e
      `R/evolving.R:354`.
    - **Respaldo forte.** Leibold et al. (2022, Annu. Rev., p. 317), entre as perguntas
      futuras: "How does the frequency of patch-level extinction events alter evolutionary
      community assembly processes?"
    - Direto: Abernethy (2021), com sequências de perturbação num modelo eco-evolutivo espacial.
    - **Respondida em 2026-12-30 (ROADMAP, 2zzzu), para a monopolização:** estável com extinção
      rara, cai com extinção frequente, sem máximo intermediário.
33. **(Acrescentada em 2026-12-30, pergunta do usuário.)** Qual é o papel das espécies quase
    neutras na dinâmica de uma metacomunidade estruturada por nichos, e dá para detectá-las?
    - **Definição a usar.** Espécies ecologicamente equivalentes não são necessariamente neutras:
      a deriva só aparece se o efeito de cada espécie sobre si mesma for igual ao efeito sobre as
      outras da guilda (McPeek & Siepielski 2019). Então a definição precisa de duas condições,
      diferença de aptidão pequena e estabilização pequena (Adler et al. 2007), medidas contra a
      força da deriva demográfica. O limiar (vantagem de rara bem menor que 1/N, por analogia com
      a genética de populações) é proposta nossa, a verificar.
    - **Parte A, papel (simulação).** Pôr uma guilda de espécies quase equivalentes dentro de uma
      comunidade com nichos e variar o número delas e a distância entre elas. Comparar com a mesma
      comunidade em que a guilda é uma espécie só, com a mesma abundância total. Respostas:
      riqueza local e regional, substituição no tempo, estabilidade da abundância total, taxas de
      invasão das outras espécies e tempo até a perda por deriva. A previsão de Gravel et al.
      (2006) é que as espécies redundantes dependam da imigração, e as complementares, do ambiente.
    - **Parte B, detecção (ABC).** O ABC pode ajudar, com uma mudança de alvo: em vez de escolher
      entre comunidade neutra e de nicho, estimar a fração de espécies quase neutras e, depois, a
      probabilidade de cada par ser equivalente. Começar pela recuperação com verdade conhecida.
      O esperado (julgamento nosso) é que uma foto das abundâncias não baste para apontar espécies
      e que séries temporais e traits ajudem. O exame crítico é o de falsos positivos: espécies
      raras parecem neutras porque há pouco dado sobre elas.
    - **Traits como evidência: neutralidade emergente.** Scheffer & van Nes (2006) preveem grupos de
      espécies parecidas, espaçados ao longo do eixo de nicho: coexistem as bem diferentes e as bem
      parecidas. Em besouros aquáticos (Dytiscidae), Scheffer et al. (2015) acharam distribuições
      multimodais do tamanho do corpo em todas as regiões zoogeográficas (4168 espécies) e, em 1507
      amostras de valas holandesas, pares de espécies ou de tamanho parecido ou com razão de 1,35 ou
      mais, com poucas diferenças de 10% a 20%. Vergnon et al. (2012) ligam o mesmo processo a
      distribuições de abundância multimodais.
      *Uso aqui:* dar ao ABC estatísticas da distribuição dos traits: número de grupos, razão entre o
      espaçamento dos grupos e a largura dentro deles, e pares com diferença intermediária, por
      sítio e na região. D'Andrea et al. (2019) dão medidas de agrupamento sem parâmetros livres e
      ponderadas pela abundância, testadas com deriva e imigração.
      *Cuidados:* grupo não prova neutralidade. Os próprios Scheffer et al. (2015) dizem que pode
      haver dimensões de nicho não medidas, e Martínez-Blancas et al. (2022) acharam competição mais
      fraca dentro dos grupos que entre eles, sinal de nicho oculto. Falta controlar a filogenia, já
      que parentes próximos têm tamanho parecido, e usar um nulo informativo (D'Andrea & Ostling
      2016). Por isso a simulação precisa de um cenário com segundo trait não medido, para ver se o
      ABC chama de neutras espécies que não são.
    - Comparar com `drift_test()` e `neutral_correlograms()`, que não classificam espécies, e com
      experimentos de perturbação de abundância simulados, que McPeek & Siepielski (2019) indicam
      como o teste crítico.
    - **Trabalhos próximos.** Leibold & McPeek (2006): espécies quase equivalentes dentro de teias
      estruturadas. Munoz & Huneman (2016): equivalência que emerge de processos de nicho.
      Mutshinda & O'Hara (2011): índice do desvio da deriva neutra, por comunidade. Munoz et al.
      (2018) e Ruffley et al. (2019): ABC para filtragem, competição e neutralidade, também por
      comunidade. Nenhum achado que classifique espécies por ABC, em busca não sistemática.
    - Difere da 8, que trata da neutralidade regional criada pela evolução; as duas podem dividir
      as simulações. A evolução pode também criar ou desfazer a guilda (Leibold et al. 2019).
    - Não mexe em `R/`: `simulate_metacommunity()`, `coexistence_mechanisms()`, `abc_table()`,
      `abc_fit()` e `abc_cv()`.

## 4. Dormência, banco de sementes e efeito de armazenamento

**Contexto.** Chesson (1994, 2000) formalizou o efeito de armazenamento. Ellner, Snyder &
Adler (2016) mostram como quantificá-lo por simulação, e Ellner et al. (2019) ampliam a
teoria para aplicações empíricas. Johnson & Hastings (2023) estendem a decomposição para
ambientes que flutuam no espaço e no tempo. Wisnoski, Leibold & Lennon (2019) propõem tratar a
dormência como dispersão no tempo dentro da metacomunidade.

**Perguntas.**

11. Dispersão no espaço e dispersão no tempo (dormência) são substitutas ou
    complementares para manter a diversidade gama? Como isso muda com a autocorrelação
    temporal do ambiente?
    - `dormancy_control()`, `env_seasonal()`, `env_space_time()`, `coexistence_mechanisms()`.
    - **Respaldo forte.** Wisnoski, Leibold & Lennon (2019, *Future directions*): "A key
      challenge will be to understand how dormancy might alter the predictions of current
      metacommunity theory … under different patterns of environmental variability (e.g.,
      spatial and temporal autocorrelation or disturbance)". Holyoak, Caspi & Redosh (2020,
      p. 9): "Much remains to explore about such complex effects of the combination of dormancy
      and dispersal in metacommunities subject to temporal environmental variation."
    - **Já atacada:** Wisnoski & Shoemaker (2022) e Wisnoski (2026, preprint postado em
      2026-12-02, com 10 espécies, 100 manchas e ruído vermelho). Sobra o cruzamento com
      evolução.
12. O efeito de armazenamento temporal e o espacial têm assinaturas separáveis nos padrões
    de beta diversidade temporal?
    - `coexistence_mechanisms()` (escalas espacial e temporal), `turnover_rates()`,
      `temporal_null()`.
    - **Respaldo moderado.** Johnson & Hastings (2023) dão o método de simulação, mas não o
      demonstram com observações. Na Discussão: "only one empirical application of MCT … has
      performed this crucial step", que é a propagação da incerteza. A pergunta vira validação:
      a decomposição recupera o mecanismo a partir de dados amostrados?

## 5. Redes dendríticas (rios)

**Contexto.** Tonkin et al. (2017) sintetizam o papel da dispersão nas metacomunidades de
rios. Tonkin, Heino & Altermatt (2017) e Altermatt (2013) tratam de rios como redes.
Carrara et al. (2012) mostraram experimentalmente que a conectividade dendrítica controla
os padrões de biodiversidade, e Muneepeerakul et al. (2008) mostraram que modelos neutros de
metacomunidade na rede predizem padrões de diversidade de peixes. Harvey et al. (2018)
mostraram que a perturbação inverte o gradiente clássico entre cabeceira e foz.

**Perguntas.**

14. Como o modo de dispersão (só pela corrente, pela corrente e contra ela, ou por terra)
    interage com a posição na rede para gerar o gradiente de diversidade entre cabeceira e
    foz? E isso é recuperável por ABC?
    - `landscape_river()`, `river_network()`, `env_river()`, `river_covariance()`,
      `dispersal_kernel()`, `abc_*`.
    - **Respaldo forte.** Brown et al. (2011, p. 319): "We strongly encourage continued work
      directed at understanding the details of dispersal in DENs". O relatório do Undermind
      aponta que falta testar se os modelos recuperam parâmetros de dispersão conhecidos.
    - Diretos parciais: Borthagaray, Teixeira de Mello & Arim (2025) e Valente-Neto et al.
      (2017) comparam hipóteses de dispersão com dados de campo, mas não testam a recuperação de
      parâmetros conhecidos.
15. Os pulsos de cheia, como perturbação e conectividade temporária, deixam rastro na
    estrutura filogenética das cabeceiras?
    - **Sem respaldo encontrado.** Os 86 trabalhos do OpenAlex sobre cheias e estrutura
      filogenética são empíricos. Nenhum texto lido enuncia a lacuna; só o relatório
      sintético do Undermind a sugere.
16. Adaptação local ao longo de uma rede dendrítica: as cabeceiras isoladas monopolizam
    mais?
    - `landscape_river()` com `simulate_evolving_metacommunity()`.
    - **Respaldo moderado.** Leibold et al. (2022, Annu. Rev., p. 316): "How do landscape
      patterns of environmental heterogeneity and movement barriers affect the role of adaptive
      evolution on community assembly?" Richardson (2026, resumo): "It will be interesting to
      find ways to partition the relative importance of different mechanisms". A combinação
      com a monopolização não aparece enunciada; Blanchet et al. (2020), sobre diversidade
      intraespecífica em rios, não a menciona.
    - Direto só com uma espécie: Fronhofer & Altermatt (2017). Nenhum com várias espécies.
    - **Respondida em 2026-12-30 (ROADMAP, 2zzzu): depende da dispersão.** +0,07 com dispersão
      intermediária; menos de 0,05 com dispersão baixa ou alta.
    - **Comparação empírica em 2026-12-31 (ROADMAP, 2zzzw): sem padrão** em dois conjuntos de
      riachos, com poder baixo; nas simulações com esses desenhos, M é menor na cabeceira (-0,02).
    - **Sinal explicado em 2026-12-31 (ROADMAP, 2zzzx):** M é maior na cabeceira com poucas espécies ou
      competição igual entre e dentro delas, e menor com 100 espécies e competição menor entre elas.
    - **Mecanismo em 2027-01-01 (ROADMAP, 2zzzy):** muda a etapa que limita a monopolização. No primeiro
      caso os imigrantes trazem a melhor espécie; no segundo, reforçam os residentes que a bloqueiam.

## 6. Estrutura filogenética e funcional como evidência de montagem

**Contexto.** Kraft et al. (2007) mostraram por simulação que a estrutura filogenética
depende da evolução dos traits, e Kembel (2009) avaliou o desempenho dos testes. Mayfield &
Levine (2010) mostraram que a exclusão competitiva pode gerar agrupamento. Cadotte & Tucker
(2017) questionam a inferência de filtragem ambiental. Gerhold et al. (2015, 2018) defendem que
os padrões filogenéticos não são proxies dos mecanismos e que o passado profundo controla a
estrutura local. Cadotte et al. (2019) revisam a congruência entre traits e filogenia. Pigot &
Etienne (2015) propõem um modelo nulo dinâmico. Kasprzyk et al. (2025) reavaliam os mecanismos
por simulação.

**Perguntas.**

17. Taxas de erro tipo I e poder de cada teste (SES MPD/MNTD, PCPS, PCC, node test, phylo
    beta, gradientes de traits) sob cenários com a verdade conhecida, cruzando modo de
    evolução do trait (BM, OU, Mk), competição e filtragem.
    - `trait_bm()`, `trait_ou()`, `trait_mk()`, `simulate_metacommunity()`, `pcps_test()`,
      `pcc_test()`, `node_test()`, `phylo_beta_test()`, `trait_gradient_test()`,
      `run_scenarios()`.
    - **Respaldo moderado; já atacada.** Kasprzyk et al. (2025, *Limitations*): o movimento
      browniano "does not accurately describe the evolution of traits under selection … or of
      traits under punctuated evolution". Miller, Farine & Trisos (2016) falam de "null models
      whose behavior and performance remains to be tested".
    - São quatro ou mais trabalhos diretos (Kraft et al. 2007; Kembel 2009; Miller et al. 2016;
      Kasprzyk et al. 2025), além do preprint do próprio mantenedor (Provete 2026). Sobra o
      nicho de OU e Mk com hierarquia de aptidão, que é a pergunta 18.
18. Quando competição com hierarquia de aptidão (Mayfield & Levine 2010) gera agrupamento,
    algum dos testes distingue isso de filtragem?
    - `competition_matrix()` com assimetria ligada ao trait.
    - **Respaldo forte.** Miller, Farine & Trisos (2016): os métodos mantêm "the sometimes
      questionable dogma that habitat filtering leads to phylogenetic clustering, and that
      competitive exclusion leads to phylogenetic overdispersion". Kasprzyk et al. (2025):
      "phylogenetic clustering or overdispersion is not a synonym of environmental filtering
      and limiting similarity".
    - Direto parcial: Götzenberger et al. (2016) fazem o teste com traits, não com filogenia.
      Godoy, Kraft & Levine (2014) é empírico.
19. Traits e filogenia levam a inferências congruentes (Cadotte et al. 2019)? Em que
    regimes de sinal filogenético eles divergem?
    - `trait_gradient_phylo()`, `trait_partition()`, `summary_stats()`.
    - **Respaldo moderado.** Pigot & Etienne (2015) mostram que o poder relativo de traits e
      filogenia depende do conservantismo. Li & Ives (2017) dizem explicitamente que não avaliam
      a congruência.
    - Diretos: Münkemüller et al. (2011), e em parte Pigot & Etienne (2015).
20. Quanto da estrutura filogenética local vem da história regional (especiação e
    colonização) e quanto da montagem ecológica atual (Gerhold et al. 2018)?
    - `region_pool()`, `colonisation_history()`, `arrival_ages()`, `range_history()`,
      `simulate_damocles()`, `simulate_evolving_metacommunity()` com `speciation_control()`.
    - **Respaldo forte.** Pigot & Etienne (2015, Discussão, p. 161): "these processes will not
      be easily distinguished using phylogenetic data alone"; "Addressing this will require a
      realistic spatially explicit model of community assembly against which traditional
      multi-sample approaches … that ignore speciation, can then be tested."
    - Diretos: Kallimanis et al. (2021); em parte Leibold et al. (2010), citado no anexo sem
      DOI conferido.

## 7. Especiação dentro da metacomunidade

**Contexto.** Hubert et al. (2015) revisam modelos de especiação em metacomunidades.
Pontarp et al. (2019, TREE) defendem modelos mecanísticos eco-evolutivos, e Pontarp,
Brännström & Petchey (2019, MEE) os usam com ABC. Cabral, Valente & Hartig (2017) discutem os
modelos mecanísticos em macroecologia. Aguilée et al. (2018) e Hagen et al. (2024) ligam
dispersão, competição e paisagem à especiação. Hurlbert et al. (2026) compararam oito
simuladores e acharam ligações entre processo e padrão que não se transferem de um modelo para
outro.

**Perguntas.**

21. A persistência metapopulacional prediz a taxa de especiação quando a árvore emerge da
    própria dinâmica?
    - `simulate_evolving_metacommunity()` com `speciation_control()`, `persistence()`,
      `dr_rates()`, `tip_history_metrics()`. Já implementado (`dev/plano-especiacao.md`).
    - **Respaldo moderado.** Aguilée et al. (2018, Resultados): "Speciation events are
      associated with a large enough geographic range extending over multiple sites …
      relatively small local population size". Hagen et al. (2024) mostram que a competição
      restringe as áreas, mas não enunciam a ligação com a persistência como lacuna.
    - Risco de resultado nulo alto (não entra no K): na validação 3 do plano de especiação
      ρ ≈ 0.
22. A montagem local deixa assinatura nas taxas de evolução de traits entre espécies?
    - **Sem respaldo encontrado.** Nenhum texto lido enuncia a lacuna. Drury et al. (2016)
      estimam o efeito da competição na evolução de traits, o que é adjacente.
23. O DAMOCLES ajustado a dados gerados por uma metacomunidade com especiação recupera as
    taxas reais de colonização e extinção local?
    - `simulate_evolving_metacommunity()` com especiação → `damocles_fit()` /
      `damocles_lrt()` / `damocles_test()`.
    - **Respaldo forte.** Pigot & Etienne (2015), na mesma frase citada na pergunta 20, e: o
      modelo deles "treats the dynamics of speciation, colonisation and extinction
      independently". Xu & Etienne (2018, pp. 10–11): "A more general model for any number of
      locations is required to explore if local diversity-dependence can reliably be detected";
      e "the parameters inferred using the nonspatial tool bear some relationship to the real
      processes, but should not be interpreted too literally."
    - Nenhuma validação direta achada.
    - **Respondida em 2026-12-30 (ROADMAP, 2zzzr): não, com colonizadores vindos só da própria
      metacomunidade.** γ é recuperada em 3 de 15 células informativas, μ em 0 de 10, e a razão
      γ/(γ+μ) em 2 de 17. A causa principal (post hoc) é a colonização crescer com o número de
      sítios ocupados. O `damocles_test()` mantém o erro tipo I num sítio (no máximo 0,055).
32. **(Acrescentada em 2026-12-25.)** As assimetrias entre espécies incipientes e boas, que
    Scherrer, Janzen & Etienne (2026, preprint) impõem ao modelo de nascimento e morte com
    especiação prolongada, emergem da dinâmica de uma metacomunidade? Em que regiões de
    dispersão, competição e largura de nicho? E as árvores resultantes caem nas regiões de
    desequilíbrio, superequilíbrio e desaceleração que eles mapeiam?
    - Eles fixam as taxas de início (b_G, b_I) e de extinção (µ_G, µ_I) por cenário: mayriano
      (b_I = 0) ou simpsoniano (b_G = b/2). No pacote, `completion` só muda o que se reconhece
      como espécie, e as linhagens incipientes seguem a mesma dinâmica que as boas. Então
      qualquer diferença entre elas tem que vir da ecologia: populações pequenas, faixa estreita,
      competição com a espécie-mãe.
    - `simulate_evolving_metacommunity()` com `speciation_control(completion = ...)`. A tabela
      `species` (pai, início, fim, destino, conclusão) dá as quatro taxas por estado, e `tree` e
      `tree_full` dão a árvore de espécies e a de linhagens, as mesmas duas árvores do preprint.
    - Maquinaria pronta (issue #341): `incipient_rates()` estima b_G, b_I, µ_G e µ_I da tabela
      `species`; a forma da árvore vem do `treeshapesim`, `tree_shape()` para γ e Colless
      normalizado pelo Yule e `fit_shape()` para o β de Aldous. O Sackin, se for preciso, vem de
      `treestats::sackin()` no script da análise.
    - **Respaldo forte.** Scherrer, Janzen & Etienne (2026, Discussão): os métodos de
      verossimilhança da especiação prolongada "ignore the information contained in tree topology
      and are restricted to cases in which good and incipient species diversify at the same
      rate", e "non-likelihood-based inference methods, such as approximate Bayesian computation
      or machine learning […], could in principle jointly use phylogenetic imbalance and
      lineage-accumulation slowdowns". Eles mesmos não modelam a ecologia que geraria as
      assimetrias.
    - Resultado a esperar: o superequilíbrio aparece só no regime mayriano com λ entre b/2 e
      b, e é a previsão mais fácil de falsificar.
    - Pode entrar no pacote C (validação da inferência filogenética com especiação endógena),
      que já usa o mesmo simulador.

## 8. Metacomunidades multitróficas

**Contexto.** Guzman et al. (2019) propõem estender a teoria de metacomunidades a vários
níveis tróficos. Gross et al. (2020) revisam os modelos de metacomunidades tróficas. Segar et
al. (2020) revisam o papel da evolução na estrutura de redes ecológicas.

**Perguntas.**

24. Diferenças na escala de dispersão entre níveis tróficos (predadores dispersam mais
    longe que presas) alteram a beta diversidade de cada nível e o acoplamento entre eles?
    - `food_web_dynamics()`, `trophic_control()`, `trophic_stats()`, `dispersal_kernel()`.
    - **Respaldo forte.** Moisset de Espanés et al. (2026, Discussão): "our conclusions apply
      to the emergent response of the metacommunity as a whole, while trophic-level-specific
      responses remain unexplored". Gross et al. (2020, §4a): "there are also examples of
      systems where predators have lesser dispersal ability than their prey"; "we feel there is
      a great need for future experiments and field observations in this area".
    - Diretos parciais: Ye & Wang (2023) variam o modo de dispersão; Moisset de Espanés et al.
      (2026) dão a beta só para a comunidade inteira. Pode incluir a separação entre *species
      sorting* e efeito de massa por nível trófico, que o relatório do Undermind também aponta
      como lacuna.
25. A evolução de traits de presas e predadores reorganiza a rede ao longo do gradiente
    espacial?
    - `trophic_control(trait_attack = ...)` com `evolution_control()`. **Falta:** essa via
      ainda é experimental. Também `trophic_stats()` e `partner_turnover()`.
    - **Respaldo forte.** Moisset de Espanés et al. (2026): "More explicit interaction-dependent
      mechanisms, such as food- and predator-induced movement or coevolutionary feedbacks,
      deserve careful attention." Gross et al. (2020, §3f): os modelos são difíceis "especially
      if multiple traits are allowed to coevolve".
    - Diretos: Bolchoun, Drossel & Allhoff (2017), e outro trabalho citado no relatório do
      Undermind, sem DOI conferido.

## 9. Eco-evolução urbana

**Contexto.** Alberti et al. (2017) documentam sinais globais de mudança fenotípica em
populações urbanas. Alberti et al. (2020) discutem a complexidade das dinâmicas
eco-evolutivas urbanas. Lepš et al. (2011) e Govaert, Pantel & De Meester (2016) dão as
partições entre troca de espécies e variação intraespecífica; Brans et al. (2017) e Dahirel et
al. (2017) as aplicam em gradientes urbanos.

**Perguntas.**

26. A urbanização filtra espécies por traits ou seleciona traits dentro das espécies? Os
    dois deixam assinaturas distintas na variância intra e interespecífica de traits ao
    longo do gradiente?
    - `trait_flex()` (partição de Lepš et al. 2011), `trait_partition()`,
      `simulate_individuals()`, `sample_individuals()`.
    - **Respaldo forte (para a parte empírica).** Brans et al. (2017, §4a): "ideally, GTV of
      all important member species of the community should be included to better grasp the
      interplay between evolutionary and non-evolutionary drivers of ITV". Alberti et al. (2020,
      p. 774): "most studies that document observations of urbanization-induced phenotypic
      changes do not establish the genetic basis of these changes". Govaert, Pantel & De Meester
      (2022, Discussão): "there are very few studies that collected the necessary data to
      decompose all potential sources of trait shifts at the community level".
    - A contribuição possível do pacote é validar as partições com a verdade conhecida. Nenhum
      texto lido enuncia essa validação como lacuna. Sobreposição com o trabalho do próprio grupo
      do mantenedor (dados de anuros urbanos no Zenodo, 2026).
27. A pergunta sobre resgate evolutivo em cidade fragmentada foi reformulada sem o recorte
    urbano e passou para o tema 11. O recorte urbano não tinha respaldo próprio e herdava o R
    baixo deste tema.

## 10. Métodos de inferência por simulação

**Contexto.** Csilléry et al. (2010) e Lintusaari et al. (2017) revisam a ABC na prática.
Pudlo et al. (2016) e Raynal et al. (2019) propõem florestas aleatórias para escolha de
modelos e para estimar parâmetros. Ruffley et al. (2019) aplicam random forest com ABC a
modelos de montagem mediada por traits. Xie, Valente & Etienne (2023) comparam ABC com máxima
verossimilhança num modelo de biogeografia de ilhas.

**Perguntas.**

28. Para modelos de metacomunidade, a ABC com random forest e a inferência neural (NPE)
    diferem na cobertura dos intervalos? Com quantas simulações cada uma se estabiliza?
    - `abc_fit()`, `abc_sequential()`, `abc_calibrate()`, `abc_recovery()`. Os pilotos de
      NPE em `data-raw/` são o ponto de partida.
    - **Respaldo moderado.** Ruffley et al. (2019, §4.1): "parameter estimation using RF is
      increasingly common", mas não a avaliam. A legenda da Fig. 3 avisa que as distribuições
      mostradas "are not posterior distributions". Xie, Valente & Etienne (2023) não avaliam a
      cobertura. Nenhum texto enuncia a comparação com NPE como lacuna; a falta de comparação
      vem do relatório do Undermind.
29. Validação cruzada espacial: os parâmetros inferidos numa região transferem para outra?
    - **Sem respaldo encontrado.** Nenhum texto lido enuncia essa lacuna. Ruffley et al. (2019)
      só sugerem comparar comunidades no mundo todo. A carta de Radchuk, Kramer-Schadt & Grimm
      (2019) sobre transferência de modelos mecanísticos não tem resumo nem texto aberto, e não
      a li.

## 11. Resgate evolutivo e resgate da comunidade em metacomunidades

Tema acrescentado depois da primeira rodada, com o mesmo método. A busca no Undermind ("T11
evolutionary and community rescue in metacommunities") achou 160 trabalhos relevantes. O OQL
do OpenAlex achou 83 artigos e revisões de 2015 a 2025.

**Contexto.** Urban et al. (2011) põem a resposta à mudança climática no quadro da
metacomunidade evolutiva. Low-Décarie et al. (2015) mostraram resgate da comunidade em
metacomunidades experimentais. Por simulação com várias espécies:

- Thompson & Fronhofer (2019) acharam que adaptação e dispersão juntas podem manter menos
  espécies que cada uma sozinha, por monopolização.
- Fielding & Pantel (2020), O'Connor, Fugère & Gonzalez (2020), Åkesson et al. (2021), Cosmo
  et al. (2023) e Kamal et al. (2025) variam interações, história de seleção e evolução da
  dispersão.
- van Eldijk, Bisschop & Etienne (2020) estudam o resgate de toda a comunidade num único sítio
  fechado.
- Xu & Osmond (2026, preprint) calculam a probabilidade de resgate com várias espécies
  competindo, sem espaço.

**Perguntas.**

27. **(Reformulada.)** Numa paisagem fragmentada sob mudança direcional, quanto da persistência
    das espécies é resgate evolutivo, quanto é resgate demográfico por imigração e quanto é
    troca de espécies? Como essa partição muda com a conectividade e a topologia da rede?
    - O contrafactual que a literatura pede sai do próprio simulador. Rodo a mesma
      metacomunidade com e sem variância genética, em todas as espécies ou numa de cada vez:
      `evolution_control(genetic_var = , mutation_var = )` aceitam um valor por espécie
      (conferido em `R/evolution.R`). Também uso `simulate_evolving_metacommunity()`,
      `env_over_time()`, `landscape_points()` / `landscape_grid()` com conectividades
      diferentes, `persistence()`, `maladaptation()` e `population_stats()`.
    - **Respaldo forte.**
      - van Eldijk, Bisschop & Etienne (2020, Discussão): "It will be interesting to see
        whether demographic rescue, by immigration, will counteract or aid evolutionary rescue
        by mutation." Nos Resultados: "there is no information in an endpoint RAC alone that
        would allow one to determine whether that RAC had been created by a neutral process or
        a CWR process."
      - Urban et al. (2011, *Future theoretical directions*, p. 162): "we know little about
        how dispersal's simultaneous effect on both species sorting and gene flow affects
        community and metacommunity responses to climate change", e "we need to develop models
        that … include multiple species and variation in the key factors that control the
        relative influence of local adaptive evolution versus species sorting: dispersal rate,
        levels of standing additive genetic variance, genetic architecture, and tolerance of
        disparate environments".
      - Xu & Osmond (2026, Discussão) pedem estudar "how community rescue outcomes depend on
        characteristics of species interaction networks (e.g., connectivity and modularity)".
      - Low-Décarie et al. (2015, Introdução): "The processes that govern community rescue
        and mediate the frequency with which it occurs are poorly understood beyond simple
        models".
    - **Concorrência.** A pergunta geral (adaptação e dispersão mantêm as espécies sob
      mudança?) já tem quatro ou mais simulações, as citadas no contexto. Na forma reformulada,
      com a partição em três componentes por contrafactual e a variação da topologia, contei
      dois trabalhos diretos e parciais. Thompson & Fronhofer (2019) comparam cenários com e
      sem potencial adaptativo, mas não separam o resgate demográfico. O'Connor, Fugère &
      Gonzalez (2020) variam a dispersão e a história de seleção. O texto de Thompson &
      Fronhofer não pede essa separação.
    - Ponte com a pergunta 7: Pantel & Hermann (2026) mostram que a importância estatística da
      evolução cai quando a dispersão e a herdabilidade sobem. Um resgate real pode, então,
      ficar invisível nos dados de levantamento.
    - **Estado em 2026-12-25.** A maquinaria do plano
      ([`plano-pergunta-27.md`](plano-pergunta-27.md)) está no pacote:
      - `counterfactual_control()`, para o argumento `counterfactual`, desliga a partir de um
        passo a adaptação local, a imigração nas células ocupadas, os genes dos imigrantes e a
        colonização de células vazias (#331);
      - `rescue_partition()` faz a partição contrafactual em φ e `critical_rate()` dá a taxa
        crítica de mudança, com `size` (#331);
      - `function_change()` (Fox & Kerr 2012) e as tabelas `reaction_norm` e `prn` de
        `trait_change()` (Govaert et al. 2016) são os estimadores observáveis da fase 3
        (#332, #334);
      - `initial_mean` de `evolution_control()` permite partir de um mapa de genótipos, para o
        estudo de caso empírico (#335);
      - `habitat_time` faz a perda e a restauração de habitat durante a corrida, para a H4
        (#337).
      O que falta é rodar: o piloto de custo, o fatorial da fase 2 e a recuperação da fase 3.
      O escore da tabela abaixo não foi recalculado: ele é de antes dessas implementações.

---

## Ranqueamento com dados (2026-12-24)

R, K e E seguem as regras da seção de métodos. Na coluna K, "n" é o número de trabalhos
diretos e "+1" marca a falta de uma peça no pacote. As colunas "Antes" dão o escore e a posição
na primeira versão.

| Posição | # | Pergunta (resumo) | Respaldo | R | K (n) | E | Escore | Antes |
|---|---|---|---|---|---|---|---|---|
| 1 | 5 | Quantas visitas a ABC precisa | Moderado | 4 | 1 (0) | 2 | 10,0 | 6,0 (6.ª) |
| 1 | 10 | Evolução rápida e mecanismos de coexistência | Forte | 4 | 1 (0) | 2 | 10,0 | 3,8 (20.ª) |
| 1 | 16 | Cabeceiras isoladas monopolizam mais? | Moderado | 4 | 1 (0) | 2 | 10,0 | 6,0 (10.ª) |
| 1 | 23 | DAMOCLES recupera taxas com especiação endógena? | Forte | 4 | 1 (0) | 2 | 10,0 | 6,0 (12.ª) |
| 5 | 1 | Estatísticas mínimas para identificar nicho, competição e dispersão | Forte | 3 | 3 (3) | 1 | 9,0 | 8,0 (3.ª) |
| 6 | 4 | Detecção com sinal filogenético gera agrupamento espúrio? | Forte | 4 | 2 (1) | 2 | 8,0 | 8,0 (1.ª) |
| 6 | 7 | Monopolização deixa rastro nos dados? | Forte | 4 | 2 (1) | 2 | 8,0 | 4,0 (18.ª) |
| 6 | 13 | Dormência e monopolização sob mudança direcional | Forte | 4 | 2 (1) | 2 | 8,0 | 6,0 (8.ª) |
| 6 | 30 | Frequência de extinção de manchas e montagem evolutiva (nova) | Forte | 4 | 2 (1) | 2 | 8,0 | — |
| 10 | 8 | Neutralidade regional evoluída vs verdadeira | Forte | 4 | 1 (0) | 3 | 6,7 | 3,3 (21.ª) |
| 11 | 2 | Estatísticas por sítio e espécie melhoram a inferência? | Forte | 3 | 2 (0, +1) | 2 | 6,0 | 4,5 (14.ª) |
| 11 | 3 | Custo de inferir com o modelo errado | Forte | 3 | 2 (1) | 2 | 6,0 | 6,0 (5.ª) |
| 11 | 14 | Modo de dispersão em rios e recuperação por ABC | Forte | 4 | 3 (2) | 2 | 6,0 | 6,0 (9.ª) |
| 11 | 18 | Hierarquia de aptidão vs filtragem | Forte | 3 | 2 (1) | 2 | 6,0 | 8,0 (2.ª) |
| 11 | 21 | Persistência prediz especiação? | Moderado | 4 | 3 (2) | 2 | 6,0 | 3,3 (22.ª) |
| 16 | 12 | Armazenamento temporal vs espacial nos dados | Moderado | 2 | 1 (0) | 2 | 5,0 | 2,0 (26.ª) |
| 17 | 19 | Traits e filogenia dão inferências congruentes? | Moderado | 3 | 3 (2) | 2 | 4,5 | 6,0 (11.ª) |
| 17 | 24 | Escala de dispersão por nível trófico e beta | Forte | 3 | 3 (2) | 2 | 4,5 | 4,5 (16.ª) |
| 17 | 27 | Resgate evolutivo vs demográfico vs troca de espécies (reformulada) | Forte | 3 | 3 (2) | 2 | 4,5 | 4,5 (17.ª) |
| 20 | 9 | Evolução × dispersão sob mudança direcional | Moderado | 4 | 4 (≥4) | 2 | 4,0 | 4,5 (15.ª) |
| 21 | 11 | Dispersão no espaço vs no tempo | Forte | 2 | 3 (3) | 2 | 3,0 | 6,0 (7.ª) |
| 21 | 20 | Passado profundo vs montagem atual | Forte | 3 | 3 (2) | 3 | 3,0 | 2,0 (28.ª) |
| 21 | 31 | Variância intraespecífica separa filtragem de competição? (nova) | Forte | 3 | 3 (2) | 3 | 3,0 | — |
| 24 | 28 | RF-ABC vs NPE: cobertura e número de simulações | Moderado | 1 | 1 (0) | 2 | 2,5 | 6,0 (13.ª) |
| 25 | 17 | Erro tipo I e poder dos testes filogenéticos | Moderado | 3 | 4 (≥4) | 3 | 2,0 | 6,7 (4.ª) |
| 25 | 25 | Coevolução reorganiza a rede trófica? | Forte | 3 | 4 (2, +1) | 3 | 2,0 | 2,0 (29.ª) |
| 27 | 26 | Urbanização filtra espécies ou seleciona traits? | Forte | 1 | 1 (0) | 3 | 1,7 | 4,0 (19.ª) |

**Fora do ranqueamento (sem respaldo encontrado):** 6 (emigração temporária vs dormência), 15
(cheias e estrutura filogenética), 22 (montagem e taxas de traits) e 29 (transferência entre
regiões). Elas não foram descartadas como ideia. Só não achei quem as enuncie como lacuna, e
por isso não as mantenho por suposição.

**Candidatas novas descartadas** porque o pacote não consegue abordá-las sem ferramenta
externa:

- Aguilée et al. (2018, Discussão): "Our results call for the development of new phylogenetic
  models that distinguish between different temporal stages of diversity-dependence and
  diversity-independence." Exigiria ajustar modelos de diversificação dependente da diversidade
  às árvores simuladas, e o pacote não tem essa função.
- Hurlbert et al. (2026): validar a inferência entre simuladores diferentes. Exigiria rodar
  outros simuladores.
- Harvey et al. (2018): perturbação ao longo da rede de rios. O pacote consegue simular, mas o
  resultado principal já foi mostrado por eles, com simulação e microcosmo.
- Pergunta 22 (montagem e taxas de traits), descartada por julgamento depois da revisão. As
  razões estão em "Intuição do revisor".

### Intuição do revisor (julgamento, não dado)

As quatro perguntas sem respaldo saíram do ranqueamento por regra, não por mérito. A ausência
de quem enuncie uma lacuna pode significar só que ninguém pensou nela. Abaixo dou a minha
leitura de cada uma, com notas provisórias na mesma fórmula.

Aqui **R é julgamento meu**: não uso o R do tema, porque sem fonte não há como saber se o
público do tema se interessaria pela pergunta. K e E seguem as regras da seção de métodos.
Estas notas não entram na tabela acima e não devem ser comparadas a ela como se fossem medidas.

| # | Pergunta (resumo) | R (julgamento) | K | E | Escore provisório | Encaixe sugerido |
|---|---|---|---|---|---|---|
| 15 | Cheias e estrutura filogenética | 3 | 2 | 2 | 6,0 | Pergunta própria, perto da 14 e da 16 |
| 29 | Transferência de parâmetros entre regiões | 2 | 1 | 2 | 5,0 | Seção do pacote B |
| 6 | Emigração temporária vs dormência | 2 | 1 | 2 | 5,0 | Apêndice do artigo da pergunta 5 |
| 22 | Montagem e taxas de evolução de traits | 2 | 3 | 2 | 3,0 | Deixar de lado |

- **15. Cheias e estrutura filogenética.** O sinal que me faz apostar nela é a assimetria: 86
  estudos empíricos e nenhuma simulação no OpenAlex. Quem mede compara cheia e seca sem uma
  expectativa de referência do que a cheia deveria produzir, e gerar essa expectativa é o que o
  pacote faz (`river_floods()`, `env_pulse()`, `phylo_beta_test()`). O contexto do Pantanal já
  está em `data-raw/`. Pus K = 2 em vez de 1 porque o rastro filogenético de um pulso pode ser
  fraco e o resultado sair nulo.
- **29. Transferência entre regiões.** Não rende artigo sozinha, mas o revisor de um artigo de
  ABC quase certamente vai perguntar por ela. `data-raw/abc_cv.R` já valida por blocos
  espaciais dentro de uma paisagem. Falta ajustar numa paisagem e prever outra, o que pede um
  script novo, não função nova.
- **6. Emigração temporária vs dormência.** Interessa sobretudo a quem trabalha com modelos de
  ocupação. É barata, porque `observe_detection(step_availability = )` e `dormancy_control()`
  já existem, e cabe como apêndice do artigo de detecção.
- **22. Montagem e taxas de traits.** Drury et al. (2016) já estimam o efeito da competição na
  evolução de traits, o que tira boa parte da novidade. E a assinatura nas taxas deve ser fraca
  e confundida com o próprio modo de evolução. Por isso o K maior; é a que eu deixaria de lado.

**Veredito.** Nenhuma das quatro volta à tabela de dados, porque a regra de exigir fonte
continua valendo para ela. No plano de trabalho, porém, fica assim:

- **15: mantida como pergunta própria.** É a única das quatro que justifica um artigo sozinha.
  O risco é o resultado sair nulo, e por isso vale rodar primeiro um piloto barato: um pulso
  de cheia em `river_floods()` e o `phylo_beta_test()` antes e depois. Se o efeito aparecer
  acima do ruído entre réplicas, a pergunta segue.
- **29: mantida, mas dentro do pacote B.** Entra como seção de validação do artigo de ABC, não
  como pergunta própria.
- **6: mantida, mas dentro da pergunta 5.** Entra como apêndice do artigo de detecção. Só vale
  a pena se o artigo da pergunta 5 for feito.
- **22: descartada.** Passa para as candidatas descartadas: Drury et al. (2016) já fazem o
  essencial, e o sinal deve ser fraco e confundido com o modo de evolução.

### O que mudou em relação ao ranqueamento antigo

Os escores antigos e novos não são diretamente comparáveis, porque a escala de R e de K mudou.
O que importa é a ordem. As mudanças vêm de quatro fontes.

1. **Implementações depois da primeira versão.** A pergunta 10 foi da 20.ª para a 1.ª: a #321
   pôs `coexistence_mechanisms()` com suporte a `evolution`, e o E caiu de 4 para 2. Além disso,
   Yamamichi et al. (2022) enunciam o passo para comunidades com várias espécies, e só achei
   trabalhos com duas espécies. A pergunta 4 continua no alto; a #322 virou
   `phylo_probabilities()`.
2. **Respaldo e ausência de concorrentes.** Subiram as perguntas que um texto pede
   explicitamente e que ninguém atacou: a 23, com Pigot & Etienne (2015) e Xu & Etienne (2018);
   a 7, com Leibold et al. (2022); a 8, com Leibold et al. (2019); a 16, com só um estudo de uma
   espécie. Na primeira versão eu tinha posto risco alto em 8 e 21 por esperar um resultado
   nulo. A definição nova de K mede a concorrência, não esse risco, e por isso elas sobem; o
   aviso continua nas observações.
3. **Concorrência que eu não tinha visto.**
   - A pergunta 17 caiu da 4.ª para a 25.ª: são quatro ou mais simulações diretas, incluindo o
     preprint do próprio mantenedor.
   - A 11 caiu da 7.ª para a 21.ª: Wisnoski & Shoemaker (2022) e o preprint de Wisnoski (2026),
     postado em 2 de dezembro, cobrem o essencial.
   - A 13 se manteve, mas mudou de forma. Lin et al. (2024) testaram e acharam o contrário da
     hipótese, então a pergunta passa a ser o caso direcional da Tabela 2 de Wisnoski et al.
     (2019).
4. **Métricas de publicação por tema.**
   - O tema 5 (rios) tem as melhores métricas de citação, o que ajuda as perguntas 14 e 16.
   - O tema 4 (dormência) tem FWCI baixo, o que puxa a 11 e a 12 para baixo.
   - O tema 9 (urbano) cresce mais que todos, mas tem o menor FWCI, e o OQL pega ruído. Por
     isso a pergunta 26 caiu.
   - O tema 10 é dominado por ABC de genética de populações, por isso a pergunta 28 caiu. Neste
     caso o dado provavelmente subestima o retorno de um artigo de métodos para ecólogos de
     comunidade; é o ponto em que eu mais desconfio da métrica.

5. **Reformulação da pergunta 27 (rodada posterior).** Na primeira rodada ela ficou em último
   (1,5), presa ao tema urbano. Reformulada como partição do resgate numa paisagem fragmentada,
   ganhou um tema próprio (11), respaldo forte em texto completo e R = 3, e subiu para a 17.ª
   (4,5). O K continua 3, porque Thompson & Fronhofer (2019) e O'Connor, Fugère & Gonzalez
   (2020) atacam partes dela.

A pergunta 18 caiu da 2.ª para a 11.ª. O respaldo é forte, mas o tema 6 tem R médio, e
Götzenberger et al. (2016) já fizeram a versão com traits.

### Pacotes de artigo

- **A. Monopolização no espaço e no tempo** (7 + 13 + 16 + 30). Virou o pacote mais forte: as
  quatro perguntas estão entre as nove primeiras, têm respaldo em texto completo e reúsam o mesmo
  simulador. O ponto novo é o caso direcional da dormência. A pergunta 27 reformulada usa o
  mesmo simulador e o mesmo contrafactual, e pode virar um segundo artigo do mesmo pacote: a
  monopolização é um dos caminhos pelos quais a evolução faz o resgate falhar.
- **B. O que dá para inferir de dados de metacomunidade** (1 + 2 + 3 + 5, mais 31 se houver
  fôlego para a simulação individual). Artigo de métodos de ABC em cima dos estudos em
  `data-raw/`. A pergunta 2 pede estatísticas por sítio em `summary_stats()`. A pergunta 29
  entra como seção de validação, e a 6 como apêndice da 5 (ver "Intuição do revisor").
- **C. Validação da inferência filogenética com especiação endógena** (20 + 21 + 23). Pigot &
  Etienne (2015) pedem exatamente isso, e o pacote tem o simulador e o DAMOCLES.
- **D. Coexistência com evolução** (10, com 12 como apêndice de validação).
- **E. Confiabilidade dos testes filogenéticos** (4 + 18 + 19). Perdeu a 17, que está furada, e
  passa a se apoiar na detecção com sinal filogenético e na hierarquia de aptidão.
- **Avulsa: pergunta 15** (cheias e estrutura filogenética), a ser feita só se o piloto mostrar
  sinal. Ela fica fora do ranqueamento de dados, e o motivo está em "Intuição do revisor".

## Lacunas da maquinaria (síntese)

Conferidas no código em 2026-12-24.

- Resolvidas desde a primeira versão: a decomposição da coexistência com evolução
  (`coexistence_mechanisms()`, #321) e a detectabilidade com sinal filogenético
  (`phylo_probabilities()`, #322).
- `summary_stats()` só devolve médias globais. Faltam as estatísticas por sítio e por espécie
  (pergunta 2).
- `coexistence_mechanisms()` e `storage_effect()` ainda não aceitam `evolution` junto com
  `dormancy` (`R/coexistence_mechanisms.R`, documentação de `evolution`;
  `R/storage_effect.R:237`). Isso só importa se o pacote A quiser decompor os mecanismos na
  pergunta 13.
- `trophic_control(trait_attack = ...)` continua experimental (pergunta 25).
- Resolvidas em 2026-12-25, para a pergunta 27: a partição contrafactual do resgate
  (`counterfactual_control()`, `rescue_partition()`, `critical_rate()`, #331), os estimadores
  observáveis (`function_change()` e `trait_change()` com `reaction_norm` e `prn`, #332 e #334),
  as médias genéticas iniciais por sítio (`initial_mean`, #335) e a perda de habitat durante a
  corrida (`habitat_time`, #337).
- `data-raw/abc_detection.R` fixa três visitas; `data-raw/abc_visits.R` varia o número (pergunta 5).
- O pacote não ajusta modelos de diversificação dependente da diversidade a árvores, o que
  descartou a candidata de Aguilée et al. (2018).

## Checklist do ecólogo virtual

Estado em 2026-12-30. As frentes seguem a ordem do ranqueamento e dos pacotes de artigo. "Pronto"
quer dizer que a ferramenta está no pacote e tem testes, não que a pergunta foi respondida.

### Ferramentas do pacote

- [x] `coexistence_mechanisms()` com suporte a `evolution` (issue #321, PR #324): pergunta 10.
- [x] `phylo_probabilities()`, detectabilidade com sinal filogenético (issue #322, PR #323):
  pergunta 4.
- [x] Interruptores contrafactuais, `rescue_partition()` e `critical_rate()` (#331): pergunta 27.
- [x] `function_change()` e `trait_change()` com `reaction_norm` (#332) e `prn` com linhagens
  (issue #333, PR #334): fase 3 da pergunta 27.
- [x] `initial_mean` em `evolution_control()` (#335): estudo de caso empírico da pergunta 27.
- [x] `habitat_time` em `simulate_metacommunity()`, `mc_dynamics()` e
  `simulate_evolving_metacommunity()` (#337): H4 da pergunta 27.
- [x] Estatísticas por sítio e por espécie em `summary_stats(internal = TRUE)` (#339): pergunta 2
  (pacote B).
- [x] Script de ABC que varia o número de visitas, `data-raw/abc_visits.R` (#339): pergunta 5
  (pacote B).
- [ ] `coexistence_mechanisms()` e `storage_effect()` com `evolution` e `dormancy` juntos: só se
  o pacote A for decompor os mecanismos na pergunta 13.
- [x] `trophic_control(trait_attack = ...)` deixar de ser experimental (2026-12-25, PR #340):
  pergunta 25.
- [x] Forma da árvore (com o `treeshapesim`) e taxas de linhagens incipientes e boas
  (`incipient_rates()`, issue #341): pergunta 32.

### Pergunta 27: partição do resgate

As fases são as de [`plano-pergunta-27.md`](plano-pergunta-27.md).

- [x] Fase 0: definição formal e casos-limite verificados, no artigo `rescue-partition`.
- [x] Fase 1: implementação (#331, #332, #334, #335, #337).
- [x] Fase 1: piloto para medir o tempo de uma corrida e dimensionar o fatorial (2026-12-25).
- [x] Fase 2: o fatorial (topologia, dispersão, variância genética, ritmo da mudança, riqueza,
  competição): H1 a H3 sustentadas (2026-12-26). Sensibilidade em 90 células (2026-12-27): os
  vereditos não mudam entre as três definições, mas nesse subconjunto H2 não é sustentada.
- [x] H4: perda de habitat durante a corrida com `habitat_time`: sustentada (2026-12-28).
- [ ] Extensão da H4 com variância genética dinâmica (`mutation_var` e deriva).
- [x] Fase 3: recuperação dos φ verdadeiros a partir de dados observados, com os estimadores de
  Govaert et al. (2016) e Fox & Kerr (2012) e uma regressão ABC (2026-12-26): φ_A é recuperado;
  φ_T, só dentro da mesma topologia; φ_D reflete sobretudo o cenário; φ_F não.
- [ ] Estudo de caso empírico com `initial_mean`, se houver dados (as fontes estão na seção 4
  do plano).
- [ ] Fase 4: decidir entre artigo de métodos e artigo de teoria, e escrever.

### Pacotes de artigo

- **A. Monopolização no espaço e no tempo** (7, 13, 16, 30)
  - [x] Simulador e contrafactual disponíveis.
  - [x] Desenho dos experimentos das quatro perguntas.
  - [x] Rodadas (2026-12-30, 2zzzu).
  - [ ] Comparação empírica e manuscrito.
- **B. O que dá para inferir de dados de metacomunidade** (1, 2, 3, 5; 31 se houver fôlego)
  - [x] Estatísticas por sítio e por espécie (pergunta 2; rodado em 2026-12-29, 2zzzm).
  - [x] Script que varie o número de visitas (pergunta 5; rodado em 2026-12-29, 2zzzm).
  - [ ] Pergunta 5 com detecção variável entre espécies, e a pergunta 6 como apêndice.
  - [ ] Validação entre paisagens: ajustar numa e prever outra (pergunta 29, script novo).
  - [ ] Rodadas e manuscrito.
- **C. Validação da inferência filogenética com especiação endógena** (20, 21, 23, 32)
  - [x] Simulador com especiação e DAMOCLES disponíveis.
  - [x] Forma da árvore e taxas por estado (issue #341), para a pergunta 32.
  - [x] Pergunta 23: rodada em 2026-12-30 (2zzzr).
  - [ ] Continuação da 23: pool externo grande e constante, e poder do teste com vários sítios.
  - [ ] Rodadas das perguntas 20, 21 e 32, e manuscrito.
- **D. Coexistência com evolução** (10, com 12 como apêndice)
  - [x] `coexistence_mechanisms()` com `evolution`.
  - [x] Pergunta 10: rodada em 2026-12-30 (2zzzs), com duas extensões (2zzzt).
  - [x] Continuação da 10: competição dependente dos traits, deriva e variância dinâmica (2zzzt).
  - [ ] Pergunta 12 como apêndice, e manuscrito.
- **E. Confiabilidade dos testes filogenéticos** (4, 18, 19)
  - [x] `phylo_probabilities()` para a pergunta 4.
  - [x] Pergunta 4: rodada em 2026-12-29/30 (2zzzp).
  - [ ] Perguntas 18 e 19, e manuscrito.
- **Avulsa: pergunta 15** (cheias e estrutura filogenética)
  - [ ] Piloto barato: um pulso de cheia em `river_floods()` e `phylo_beta_test()` antes e
    depois. Só segue se o efeito aparecer acima do ruído entre réplicas.

## Sobreposição com trabalhos do próprio grupo

- Pergunta 17: o preprint Provete (2026), na EcoEvoRxiv, já cobre parte do desempenho dos
  métodos filogenéticos.
- Pergunta 26: o grupo tem dados de anuros em cidades do Sul Global, depositados no Zenodo em
  2026. Não conferi o DOI desse conjunto de dados, por isso ele não está nas referências.

## Referências

Todos os DOIs abaixo foram conferidos com `resolve_references` do OpenAlex em 2026-12-24, e
todos tiveram correspondência exata (114 de 114, contando os DOIs de preprints; os oito do
tema 11 entraram numa rodada posterior). Quando o ano do OpenAlex difere do ano citado no
texto, em geral por causa da data da versão online, ele aparece entre parênteses.
Os trechos de texto completo foram lidos pelo Undermind (`ask_references`). Em Leibold et al.
(2022, Oikos), Govaert, Pantel & De Meester (2022), Li & Ives (2017) e Miller, Farine & Trisos
(2016), o texto lido pode ser o do preprint; o DOI citado é o da versão publicada.

- Abernethy, G. M. 2021. Sequences of patch disturbance in a spatial eco-evolutionary model.
  Commun. Nonlinear Sci. Numer. Simul. doi:10.1016/j.cnsns.2021.105746
- Adler, P. B., HilleRisLambers, J. & Levine, J. M. 2007. A niche for neutrality. Ecol. Lett.
  doi:10.1111/j.1461-0248.2006.00996.x
- Aguilée, R., Gascuel, F., Lambert, A. & Ferriere, R. 2018. Clade diversification dynamics and
  the biotic and abiotic controls of speciation and extinction rates. Nat. Commun.
  doi:10.1038/s41467-018-05419-7
- Alberti, M. et al. 2017. Global urban signatures of phenotypic change in animal and plant
  populations. PNAS. doi:10.1073/pnas.1606034114
- Alberti, M. et al. 2020. The complexity of urban eco-evolutionary dynamics. BioScience.
  doi:10.1093/biosci/biaa079
- Altermatt, F. 2013. Diversity in riverine metacommunities: a network perspective. Aquatic
  Ecology. doi:10.1007/s10452-013-9450-3
- Blanchet, S. et al. 2020. A river runs through it: the causes, consequences, and management
  of intraspecific diversity in river networks. Evol. Appl. doi:10.1111/eva.12941
- Bolchoun, L., Drossel, B. & Allhoff, K. T. 2017. Spatial topologies affect local food web
  structure and diversity in evolutionary metacommunities. Sci. Rep.
  doi:10.1038/s41598-017-01921-y
- Borthagaray, A. I., Teixeira de Mello, F. & Arim, M. 2025. Inferring riverscape dispersal
  processes from fish biodiversity patterns. J. Anim. Ecol. doi:10.1111/1365-2656.70033
- Botta-Dukát, Z. & Czúcz, B. 2015. Testing the ability of functional diversity indices to
  detect trait convergence and divergence using individual-based simulation. Methods Ecol.
  Evol. doi:10.1111/2041-210x.12450
- Brans, K. I. et al. 2017. Eco-evolutionary dynamics in urbanized landscapes: evolution,
  species sorting and the change in zooplankton body size along urbanization gradients. Phil.
  Trans. R. Soc. B. doi:10.1098/rstb.2016.0030
- Brown, B. L. et al. 2011. Metacommunity theory as a multispecies, multiscale framework for
  studying the influence of river network structure on riverine communities and ecosystems. J.
  N. Am. Benthol. Soc. doi:10.1899/10-129.1
- Cabral, J. S., Valente, L. & Hartig, F. 2017. Mechanistic simulation models in
  macroecology and biogeography: state-of-art and prospects. Ecography.
  doi:10.1111/ecog.02480 (OpenAlex: 2016)
- Cadotte, M. W. & Tucker, C. M. 2017. Should environmental filtering be abandoned? Trends
  Ecol. Evol. doi:10.1016/j.tree.2017.03.004
- Cadotte, M. W., Carboni, M., Si, X. & Tatsumi, S. 2019. Do traits and phylogeny support
  congruent community diversity patterns and assembly inferences? J. Ecol.
  doi:10.1111/1365-2745.13247
- Carrara, F. et al. 2012. Dendritic connectivity controls biodiversity patterns in
  experimental metacommunities. PNAS. doi:10.1073/pnas.1119651109
- Chesson, P. 1994. Multispecies competition in variable environments. Theor. Popul. Biol.
  doi:10.1006/tpbi.1994.1013
- Chesson, P. 2000. Mechanisms of maintenance of species diversity. Annu. Rev. Ecol. Syst.
  doi:10.1146/annurev.ecolsys.31.1.343
- Cosmo, L. G., Sales, L. P., Guimarães, P. R. & Pires, M. M. 2023. Mutualistic coevolution
  and community diversity favour persistence in metacommunities under environmental changes.
  Proc. R. Soc. B. doi:10.1098/rspb.2022.1909
- Csilléry, K., Blum, M. G. B., Gaggiotti, O. E. & François, O. 2010. Approximate Bayesian
  Computation (ABC) in practice. Trends Ecol. Evol. doi:10.1016/j.tree.2010.04.001
- D'Andrea, R. & Ostling, A. 2016. Challenges in linking trait patterns to niche differentiation.
  Oikos. doi:10.1111/oik.02979
- D'Andrea, R., Riolo, M. & Ostling, A. M. 2019. Generalizing clusters of similar species as a
  signature of coexistence under competition. PLoS Comput. Biol. doi:10.1371/journal.pcbi.1006688
- Dahirel, M., Dierick, J., De Cock, M. & Bonte, D. 2017. Intraspecific variation shapes
  community-level behavioral responses to urbanization in spiders. Ecology.
  doi:10.1002/ecy.1915
- De Meester, L. et al. 2016. Evolving perspectives on monopolization and priority effects.
  Trends Ecol. Evol. doi:10.1016/j.tree.2015.12.009
- De Meester, L. et al. 2019. Analysing eco-evolutionary dynamics: the challenging
  complexity of the real world. Funct. Ecol. doi:10.1111/1365-2435.13261
- Drury, J. P., Clavel, J., Manceau, M. & Morlon, H. 2016. Estimating the effect of competition
  on trait evolution using maximum likelihood inference. Syst. Biol. doi:10.1093/sysbio/syw020
- Ellner, S. P., Snyder, R. E. & Adler, P. B. 2016. How to quantify the temporal storage
  effect using simulations instead of math. Ecol. Lett. doi:10.1111/ele.12672
- Ellner, S. P., Snyder, R. E., Adler, P. B. & Hooker, G. 2019. An expanded modern
  coexistence theory for empirical applications. Ecol. Lett. doi:10.1111/ele.13159
  (OpenAlex: 2018)
- Etienne, R. S. & Rosindell, J. 2012. Prolonging the past counteracts the pull of the
  present: protracted speciation can explain observed slowdowns in diversification. Syst.
  Biol. doi:10.1093/sysbio/syr091
- Fielding, A. P. & Pantel, J. H. 2020. Eco-evolutionary feedbacks and the maintenance of
  metacommunity diversity in a changing environment. Genes. doi:10.3390/genes11121433
- Frishkoff, L. O., de Valpine, P. & M'Gonigle, L. K. 2017. Phylogenetic occupancy models
  integrate imperfect detection and phylogenetic signal to analyze community structure.
  Ecology. doi:10.1002/ecy.1631
- Fronhofer, E. A. & Altermatt, F. 2017. Classical metapopulation dynamics and
  eco-evolutionary feedbacks in dendritic networks. Ecography. doi:10.1111/ecog.02761
- Gerhold, P. et al. 2015. Phylogenetic patterns are not proxies of community assembly
  mechanisms (they are far better). Funct. Ecol. doi:10.1111/1365-2435.12425
- Gerhold, P. et al. 2018. The deep past controls the phylogenetic structure of present,
  local communities. Annu. Rev. Ecol. Evol. Syst. doi:10.1146/annurev-ecolsys-110617-062348
- Godoy, O., Kraft, N. J. B. & Levine, J. M. 2014. Phylogenetic relatedness and the
  determinants of competitive outcomes. Ecol. Lett. doi:10.1111/ele.12289
- Gravel, D., Canham, C. D., Beaudet, M. & Messier, C. 2006. Reconciling niche and neutrality: the
  continuum hypothesis. Ecol. Lett. doi:10.1111/j.1461-0248.2006.00884.x
- Götzenberger, L. et al. 2016. Which randomizations detect convergence and divergence in
  trait-based community assembly? A test of commonly used null models. J. Veg. Sci.
  doi:10.1111/jvs.12452
- Govaert, L., Pantel, J. H. & De Meester, L. 2016. Eco-evolutionary partitioning metrics:
  assessing the importance of ecological and evolutionary contributions to population and
  community change. Ecol. Lett. doi:10.1111/ele.12632
- Govaert, L., Pantel, J. H. & De Meester, L. 2022. Quantifying eco-evolutionary contributions
  to trait divergence in spatially structured systems. Ecol. Monogr. doi:10.1002/ecm.1531
  (preprint: doi:10.1101/677526)
- Govaert, L. et al. 2021. Integrating fundamental processes to understand
  eco-evolutionary community dynamics and patterns. Funct. Ecol. doi:10.1111/1365-2435.13880
- Gross, T. et al. 2020. Modern models of trophic meta-communities. Phil. Trans. R. Soc. B.
  doi:10.1098/rstb.2019.0455
- Guillera-Arroita, G. 2017. Modelling of species distributions, range dynamics and
  communities under imperfect detection: advances, challenges and opportunities. Ecography.
  doi:10.1111/ecog.02445 (OpenAlex: 2016)
- Guzman, L. M. et al. 2019. Towards a multi-trophic extension of metacommunity ecology.
  Ecol. Lett. doi:10.1111/ele.13162 (OpenAlex: 2018)
- Guzman, L. M. et al. 2022. Accounting for temporal change in multiple biodiversity
  patterns improves the inference of metacommunity processes. Ecology. doi:10.1002/ecy.3683
- Hagen, O., Viana, D. S., Wiegand, T., Chase, J. M. & Onstein, R. E. 2024. The
  macro-eco-evolutionary interplay between dispersal, competition and landscape structure in
  generating biodiversity. Phil. Trans. R. Soc. B. doi:10.1098/rstb.2023.0140
- Hart, S. P., Usinowicz, J. & Levine, J. M. 2017. The spatial scales of species
  coexistence. Nat. Ecol. Evol. doi:10.1038/s41559-017-0230-7
- Hart, S. P., Turcotte, M. M. & Levine, J. M. 2019. Effects of rapid evolution on species
  coexistence. PNAS. doi:10.1073/pnas.1816298116
- Harvey, É., Gounand, I., Fronhofer, E. A. & Altermatt, F. 2018. Disturbance reverses
  classic biodiversity predictions in river-like landscapes. Proc. R. Soc. B.
  doi:10.1098/rspb.2018.2441
- Hogg, S., Wang, Y. & Stone, L. 2021. Effectiveness of joint species distribution models in
  the presence of imperfect detection. Methods Ecol. Evol. doi:10.1111/2041-210x.13614
- Holyoak, M., Caspi, T. & Redosh, L. W. 2020. Integrating disturbance, seasonality,
  multi-year temporal dynamics, and dormancy into the dynamics and conservation of
  metacommunities. Front. Ecol. Evol. doi:10.3389/fevo.2020.571130
- Huang, C.-L., Zelený, D. & Chang-Yang, C.-H. 2023. Integrating several analytical methods
  to assess strength of ecological processes behind metacommunity assembly. Oikos.
  doi:10.1111/oik.10166
- Hubert, N., Calcagno, V., Etienne, R. S. & Mouquet, N. 2015. Metacommunity speciation
  models and their implications for diversification theory. Ecol. Lett.
  doi:10.1111/ele.12458
- Hurlbert, A. H. et al. 2026. Evaluating the robustness of process-pattern links using
  phylogenies: insights from a comparison of eight simulation models. Syst. Biol.
  doi:10.1093/sysbio/syag050
- Janzen, T. & Etienne, R. S. 2024. Phylogenetic tree statistics: a systematic overview using
  the new R package 'treestats'. Mol. Phylogenet. Evol. doi:10.1016/j.ympev.2024.108168
- Johnson, E. C. & Hastings, A. 2023. Coexistence in spatiotemporally fluctuating
  environments. Theor. Ecol. doi:10.1007/s12080-022-00549-7
- Kallimanis, A. S. et al. 2021. Ability of current phylogenetic clustering to detect
  speciation history. Front. Ecol. Evol. doi:10.3389/fevo.2021.617356
- Kamal, P., Thompson, P. L., Lewis, N. & Fronhofer, E. A. 2025. Dispersal evolution can only
  rescue a limited set of species from climate change. Proc. R. Soc. B.
  doi:10.1098/rspb.2025.0116 (preprint de 2024: doi:10.1101/2024.12.05.626982)
- Kasprzyk, T., Dauby, G., Vanderpoorten, A. & Hardy, O. J. 2025. Mechanisms of community
  assembly through the lens of phylogenetic diversity: a critical reappraisal. Syst. Biol.
  doi:10.1093/sysbio/syaf062
- Kembel, S. W. 2009. Disentangling niche and neutral influences on community assembly:
  assessing the performance of community phylogenetic structure tests. Ecol. Lett.
  doi:10.1111/j.1461-0248.2009.01354.x
- Kendall, W. L., Nichols, J. D. & Hines, J. E. 1997. Estimating temporary emigration using
  capture–recapture data with Pollock's robust design. Ecology.
  doi:10.1890/0012-9658(1997)078[0563:ETEUCR]2.0.CO;2
- Kéry, M. & Gregg, K. B. 2004. Demographic estimation methods for plants with dormancy.
  Anim. Biodivers. Conserv. doi:10.32800/abc.2004.27.0129
- Kraft, N. J. B., Cornwell, W. K., Webb, C. O. & Ackerly, D. D. 2007. Trait evolution,
  community assembly, and the phylogenetic structure of ecological communities. Am. Nat.
  doi:10.1086/519400
- Leibold, M. A. & McPeek, M. A. 2006. Coexistence of the niche and neutral perspectives in
  community ecology. Ecology. doi:10.1890/0012-9658(2006)87[1399:cotnan]2.0.co;2
- Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A. & Vanoverbeke, J. 2019.
  Regional neutrality evolves through local adaptive niche evolution. PNAS.
  doi:10.1073/pnas.1808615116
- Leibold, M. A. et al. 2022. The internal structure of metacommunities. Oikos.
  doi:10.1111/oik.08618 (OpenAlex: 2021; preprint: doi:10.1101/2020.07.04.187955)
- Leibold, M. A., Govaert, L., Loeuille, N., De Meester, L. & Urban, M. C. 2022. Evolution
  and community assembly across spatial scales. Annu. Rev. Ecol. Evol. Syst.
  doi:10.1146/annurev-ecolsys-102220-024934
- Lepš, J., de Bello, F., Šmilauer, P. & Doležal, J. 2011. Community trait response to
  environment: disentangling species turnover vs intraspecific trait variability effects.
  Ecography. doi:10.1111/j.1600-0587.2010.06904.x
- Li, D. & Ives, A. R. 2017. The statistical need to include phylogeny in trait-based analyses
  of community composition. Methods Ecol. Evol. doi:10.1111/2041-210x.12767
- Lin, J.-H., Han, B.-P., Urban, M. C. & De Meester, L. 2024. The role of dormant propagule
  banks in shaping eco-evolutionary dynamics of community assembly. bioRxiv (preprint).
  doi:10.1101/2024.11.03.621703
- Lintusaari, J. et al. 2017. Fundamentals and recent developments in Approximate Bayesian
  Computation. Syst. Biol. doi:10.1093/sysbio/syw077 (OpenAlex: 2016)
- Low-Décarie, É. et al. 2015. Community rescue in experimental metacommunities. PNAS.
  doi:10.1073/pnas.1513125112
- Ma, K. & Tu, Q. 2022. Random sampling associated with microbial profiling leads to
  overestimated stochasticity inference in community assembly. Front. Microbiol.
  doi:10.3389/fmicb.2022.1011269
- Martínez-Blancas, A., Belaustegui, I. X. & Martorell, C. 2022. Species alliances and hidden niche
  dimensions drive species clustering along a hydric gradient in a semiarid grassland. Ecol. Lett.
  doi:10.1111/ele.14122
- Mayfield, M. M. & Levine, J. M. 2010. Opposing effects of competitive exclusion on the
  phylogenetic structure of communities. Ecol. Lett. doi:10.1111/j.1461-0248.2010.01509.x
- McPeek, M. A. & Siepielski, A. M. 2019. Disentangling ecologically equivalent from neutral
  species: the mechanisms of population regulation matter. J. Anim. Ecol.
  doi:10.1111/1365-2656.13072
- Miller, E. T., Farine, D. R. & Trisos, C. H. 2016. Phylogenetic community structure metrics
  and null models: a review with new methods and software. Ecography. doi:10.1111/ecog.02070
- Moisset de Espanés, P., Borthagaray, A. I., Arim, M. & Ramos-Jiliberto, R. 2026. Dispersal
  mode and spatial heterogeneity shape the interaction between adaptation and dispersal in
  multitrophic metacommunities. Sci. Rep. (no prelo). doi:10.1038/s41598-026-59353-6
- Morita, K. & Yamamichi, M. 2024. Character displacement or priority effects: immigration
  timing can affect community assembly with rapid evolution. Proc. R. Soc. B.
  doi:10.1098/rspb.2024.2145
- Muneepeerakul, R. et al. 2008. Neutral metacommunity models predict fish diversity
  patterns in Mississippi–Missouri basin. Nature. doi:10.1038/nature06813
- Munoz, F. & Huneman, P. 2016. From the neutral theory to a comprehensive and multiscale theory
  of ecological equivalence. Q. Rev. Biol. doi:10.1086/688098
- Munoz, F. et al. 2018. ecolottery: simulating and assessing community assembly with environmental
  filtering and neutral dynamics in R. Methods Ecol. Evol. doi:10.1111/2041-210x.12918
- Mutshinda, C. M. & O'Hara, R. B. 2011. Integrating the niche and neutral perspectives on
  community structure and dynamics. Oecologia. doi:10.1007/s00442-010-1831-x
- Münkemüller, T. et al. 2011. From diversity indices to community assembly processes: a test
  with simulated data. Ecography. doi:10.1111/j.1600-0587.2011.07259.x
- O'Connor, L. M. J., Fugère, V. & Gonzalez, A. 2020. Evolutionary rescue is mediated by the
  history of selection and dispersal in diversifying metacommunities. Front. Ecol. Evol.
  doi:10.3389/fevo.2020.517434
- Ovaskainen, O., Rybicki, J. & Abrego, N. 2019. What can observational data reveal about
  metacommunity processes? Ecography. doi:10.1111/ecog.04444
- Overcast, I. et al. 2021. A unified model of species abundance, genetic diversity, and
  functional diversity reveals the mechanisms structuring ecological communities. Mol. Ecol.
  Resour. doi:10.1111/1755-0998.13514
- Pantel, J. H. & Hermann, R. J. 2026. Detection of eco-evolutionary dynamics in communities
  using joint species distribution models. Ecol. Lett. doi:10.1111/ele.70270
- Pigot, A. L. & Etienne, R. S. 2015. A new dynamic null model for phylogenetic community
  structure. Ecol. Lett. doi:10.1111/ele.12395
- Pontarp, M. et al. 2019. The latitudinal diversity gradient: novel understanding through
  mechanistic eco-evolutionary models. Trends Ecol. Evol. doi:10.1016/j.tree.2018.11.009
  (OpenAlex: 2018)
- Pontarp, M., Brännström, Å. & Petchey, O. L. 2019. Inferring community assembly processes
  from macroscopic patterns using dynamic eco-evolutionary models and Approximate Bayesian
  Computation (ABC). Methods Ecol. Evol. doi:10.1111/2041-210X.13129
- Provete, D. B. 2026. Branching times and dispersal, not tree imbalance, govern the
  performance of phylogenetic community–environment methods. EcoEvoRxiv (preprint).
  doi:10.32942/x2xd6d
- Pudlo, P. et al. 2016. Reliable ABC model choice via random forests. Bioinformatics.
  doi:10.1093/bioinformatics/btv684 (OpenAlex: 2015)
- Radchuk, V., Kramer-Schadt, S. & Grimm, V. 2019. Transferability of mechanistic ecological
  models is about emergence. Trends Ecol. Evol. doi:10.1016/j.tree.2019.01.010
- Raynal, L. et al. 2019. ABC random forests for Bayesian parameter inference.
  Bioinformatics. doi:10.1093/bioinformatics/bty867 (OpenAlex: 2018)
- Richardson, J. S. 2026. An assessment of the mechanistic basis for the high endemism and
  landscape-scale biodiversity in headwater streams. Diversity. doi:10.3390/d18040239
- Richter, A., Nakamura, G., Iserhard, C. A. & Duarte, L. S. 2021. The hidden side of
  diversity: effects of imperfect detection on multiple dimensions of biodiversity. Ecol. Evol.
  doi:10.1002/ece3.7995
- Royle, J. A. & Nichols, J. D. 2003. Estimating abundance from repeated presence–absence
  data or point counts. Ecology. doi:10.1890/0012-9658(2003)084[0777:EAFRPA]2.0.CO;2
- Ruffley, M. et al. 2019. Identifying models of trait-mediated community assembly using
  random forests and approximate Bayesian computation. Ecol. Evol. doi:10.1002/ece3.5773
- Scheffer, M. & van Nes, E. H. 2006. Self-organized similarity, the evolutionary emergence of
  groups of similar species. PNAS. doi:10.1073/pnas.0508024103
- Scheffer, M. et al. 2015. The evolution of functionally redundant species; evidence from
  beetles. PLoS ONE. doi:10.1371/journal.pone.0137974
- Scherrer, R., Janzen, T. & Etienne, R. S. 2026. Protracted speciation explains
  phylogenetic imbalance, overbalance, and lineage-accumulation slowdowns. EcoEvoRxiv
  (preprint; sem DOI no PDF). https://ecoevorxiv.org/repository/view/16857/
- Segar, S. T. et al. 2020. The role of evolution in shaping ecological networks. Trends
  Ecol. Evol. doi:10.1016/j.tree.2020.01.004
- Si, X. et al. 2018. The importance of accounting for imperfect detection when estimating
  functional and phylogenetic community structure. Ecology. doi:10.1002/ecy.2438
- Sólymos, P., Matsuoka, S. M., Stralberg, D., Barker, N. K. S. & Bayne, E. M. 2018. Phylogeny
  and species traits predict bird detectability. Ecography. doi:10.1111/ecog.03415
- Thompson, P. L. & Fronhofer, E. A. 2019. The conflict between adaptation and dispersal
  for maintaining biodiversity in changing environments. PNAS. doi:10.1073/pnas.1911796116
- Thompson, P. L. et al. 2020. A process-based metacommunity framework linking local and
  regional scale community ecology. Ecol. Lett. doi:10.1111/ele.13568
- Tonkin, J. D. et al. 2017. The role of dispersal in river network metacommunities:
  patterns, processes, and pathways. Freshw. Biol. doi:10.1111/fwb.13037
- Tonkin, J. D., Heino, J. & Altermatt, F. 2017. Metacommunities in river networks: the
  importance of network structure and connectivity on patterns and processes. Freshw. Biol.
  doi:10.1111/fwb.13045
- Urban, M. C. et al. 2008. The evolutionary ecology of metacommunities. Trends Ecol. Evol.
  doi:10.1016/j.tree.2008.02.007
- Urban, M. C. & De Meester, L. 2009. Community monopolization: local adaptation enhances
  priority effects in an evolving metacommunity. Proc. R. Soc. B. doi:10.1098/rspb.2009.1382
- Urban, M. C., De Meester, L., Vellend, M., Stoks, R. & Vanoverbeke, J. 2011. A crucial step
  toward realism: responses to climate change from an evolving metacommunity perspective.
  Evol. Appl. doi:10.1111/j.1752-4571.2011.00208.x
- Valente, J. J., Hutchinson, R. A. & Betts, M. G. 2017. Distinguishing distribution dynamics
  from temporary emigration using dynamic occupancy models. Methods Ecol. Evol.
  doi:10.1111/2041-210x.12840
- Valente-Neto, F., Durães, L., Siqueira, T. & Roque, F. O. 2017. Metacommunity detectives:
  confronting models based on niche and stochastic assembly scenarios with empirical data from
  a tropical stream network. Freshw. Biol. doi:10.1111/fwb.13050
- van Eldijk, T. J. B., Bisschop, K. & Etienne, R. S. 2020. Uniting community ecology and
  evolutionary rescue theory: community-wide rescue leads to a rapid loss of rare species.
  Front. Ecol. Evol. doi:10.3389/fevo.2020.552268
- van der Plas, F. et al. 2015. A new modeling approach estimates the relative importance
  of different community assembly processes. Ecology. doi:10.1890/14-0454.1
- Vanoverbeke, J., Urban, M. C. & De Meester, L. 2015. Community assembly is a race between
  immigration and adaptation: eco-evolutionary interactions across spatial scales.
  Ecography. doi:10.1111/ecog.01394
- Vergnon, R., van Nes, E. H. & Scheffer, M. 2012. Emergent neutrality leads to multimodal species
  abundance distributions. Nat. Commun. doi:10.1038/ncomms1663
- Wang, Y. et al. 2025. Imperfect detection biases β diversity estimates based on whether
  species are shared between sites. Zool. Res. doi:10.24272/j.issn.2095-8137.2025.479
- Wisnoski, N. I. 2026. Dormancy strategy, dispersal, and environmental predictability
  regulate metacommunity diversity and stability across scales. bioRxiv (preprint).
  doi:10.64898/2026.11.30.770367
- Wisnoski, N. I., Leibold, M. A. & Lennon, J. T. 2019. Dormancy in metacommunities. Am.
  Nat. doi:10.1086/704168
- Wisnoski, N. I. & Shoemaker, L. G. 2022. Seed banks alter metacommunity diversity: the
  interactive effects of competition, dispersal and dormancy. Ecol. Lett.
  doi:10.1111/ele.13944 (OpenAlex: 2021)
- Xie, S., Valente, L. & Etienne, R. S. 2023. Identifying summary statistics for approximate
  Bayesian computation in a phylogenetic island biogeography model. bioRxiv (preprint).
  doi:10.1101/2023.10.13.562305
- Xu, L. & Etienne, R. S. 2018. Detecting local diversity-dependence in diversification.
  Evolution. doi:10.1111/evo.13482
- Xu, K. & Osmond, M. M. 2026. The probability of evolutionary rescue with competition:
  scaling-up from a single species to a community. bioRxiv (preprint).
  doi:10.64898/2026.09.11.751028
- Yamamichi, M., Gibbs, T. L. & Levine, J. M. 2022. Integrating eco-evolutionary dynamics and
  modern coexistence theory. Ecol. Lett. doi:10.1111/ele.14078
- Ye, X. & Wang, S. 2023. Maintenance of biodiversity in multitrophic metacommunities:
  dispersal mode matters. J. Anim. Ecol. doi:10.1111/1365-2656.13933
- Åkesson, A., Curtsdotter, A., Eklöf, A., Ebenman, B., Norberg, J. & Barabás, G. 2021. The
  importance of species interactions in eco-evolutionary community dynamics under climate
  change. Nat. Commun. doi:10.1038/s41467-021-24977-x
