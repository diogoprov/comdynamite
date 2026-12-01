# Mapa de alterações do manuscrito (JBI, Methods and Tools)

Preparado em 2026-11-30. Base: `paper/_body.qmd` em `main`, o texto submetido à JBI em
2026-11-18 e corrigido no PR #119. Esse texto cita a v0.9.0. O pacote está hoje na 0.14.0
(DOI 10.5281/zenodo.24691747), e o PR #204 (Bloco L, demografia de Leibold) já entrou no main, mas ainda não está numa versão lançada.

Este mapa não traz texto pronto. Ele lista o que o texto atual diz, o que mudou no pacote, a
fonte de cada número e as ressalvas. Os parágrafos são numerados P1–P73, na ordem em que
aparecem em `_body.qmd`. As linhas indicadas referem-se a `main` em 1814a8cd.

Orçamento: 5643 palavras declaradas na title page; o limite é 6000, o que deixa cerca de 350
palavras. Os itens A são correções, porque o texto afirma algo que já não é verdade. Os itens B
ampliam o texto e precisam caber nas palavras liberadas por cortes. Os itens C ficam para outro
artigo.

---

## A. Correções obrigatórias

### A1. Leibold et al. (2019): a replicação foi resolvida

**O que o texto diz hoje**

- Table 2, L95: "Regional neutrality reproduced; but weaker local dominance and faster
  regional drift".
- P55 (L114): local dominance mais fraca com dispersão intermediária e alta, deriva regional
  mais rápida, nenhuma das variações de G explicou.
- P59 (L123): os dois IBMs "departed in ways explained only in part"; os resultados "seem to
  depend on how genetic variance is generated and lost".
- P69 (L152): a local dominance "could not be reproduced with any of the variance regimes
  tested".
- P72 (L158), primeira limitação: loci de efeito grande, linkage e reprodução sexuada "seem to
  be what the individual-based replications missed".

**O que mudou** (PR #204, já no main; `data-raw/ibm_demography.R` e `.rds`; artigo
"Replicating Leibold et al. (2019)", nova seção "Realised dispersal in their model")

- A causa foi um erro de tradução da dispersão. No modelo deles, os nascimentos são
  logísticos por indivíduo, b N (1 − N/K), com b = 2, K = 400 e 600 microsites. O Nm = b K m / d
  supõe que cada adulto contribui 1, o que só vale numa mancha vazia. Perto do equilíbrio
  (cerca de 380 indivíduos), cada adulto contribui cerca de 0,05. Assim, Nm = 10 dá cerca de
  0,5 imigrantes por mancha e geração, e a nossa tradução usava 10, cerca de 20 vezes mais.
- A fórmula impressa no SI deles omite N_j; o código Java inclui
  (doi:10.5281/zenodo.2280982, GPL-3, só lido, nada copiado). Antes de citar, conferir
  essa referência no `.bib`: ainda não está em `paper/references.bib`.
- Um protótipo IBM com a demografia deles reproduziu a local dominance. Detalhes: m = 1,25e-3
  (o Nm = 10 deles), geração 5000, 10 réplicas, critérios fixados antes de rodar (commit
  55a7b667).
  - Nos 9 de 10 runs com as duas espécies: 50,5% das manchas ocupadas com a espécie
    pré-adaptada, 43,2% "switched" e 6,3% compartilhadas. Proporções parecidas na geração
    10.000.
  - 0,58 recrutas imigrantes por mancha e geração.
  - Conferi esses números contra o `.rds`.
- Varredura de m:
  - m = 1,25e-2 (5,8 imigrantes/geração): 97,9% pré-adaptada, ou seja, species sorting.
  - m = 1,25e-4: 51,3% switched, mas uma espécie foi perdida em 9 de 10 runs até a geração
    10.000.
- O motor populacional (o do pacote) com Nm = 1, que é o ajuste mais próximo da dispersão real
  deles, já dava 40–45% de manchas switched e 6–20% compartilhadas. Esse resultado já estava
  no artigo; o que mudou é a leitura dele.
- Testes negativos, no artigo e nos `data-raw/ibm_*.R`, todos com a dispersão alta da
  tradução antiga. Nenhum destes produziu local dominance:
  - `loci`, ou seja, 10 loci com mutação (0.12.0; PR #202);
  - `variance_selection = "sexual"`, a redução de Bulmer (0.12.0);
  - recrutamento por loteria e gerações sobrepostas;
  - seleção na sobrevivência (PR #203);
  - o IBM com dispersão alta (PR #201).

**Ressalvas, para não exagerar**

1. O IBM é um protótipo em `data-raw/`, não uma função do pacote. A próxima etapa é
   `simulate_individuals()` em `R/`, num PR separado. O texto não pode dizer que o comdynamite
   tem um motor IBM enquanto isso não estiver em `R/` e numa versão lançada.
2. O run do IBM mudou várias coisas ao mesmo tempo: nascimentos, dispersão real, número de
   microsites, variação de microsite e torus. A varredura de m aponta para a dispersão, mas o
   papel de cada fator não foi isolado. Essa ressalva está no artigo.
3. **Testado em 2026-12-01 (`data-raw/leibold_realised_dispersal.R`, hipóteses fixadas antes
   no commit 85df781c, 50 réplicas por ajuste).** O motor populacional do pacote, com G
   constante e Nm = 0,5 (a dispersão real deles):
   - reproduz a local dominance: com G de 100 a 400, 45,5–47,2% de manchas switched e 5,3–7,0%
     compartilhadas; sem evolução, 91,5% ficam com a pré-adaptada. Imigração multinomial e
     Nm = 0,25 dão o mesmo; com Nm = 1, 7,6–13,4% compartilhadas;
   - reproduz a regional neutrality: R² do tipo de mancha ≤ 0,001 para composição e 0,86–0,91
     para o ótimo médio;
   - **não** reproduz a persistência: as duas espécies chegam à geração 10.000 em só 9 a 19 de
     50 réplicas (18–38%), contra 9 de 10 no IBM e 50 de 50 sem evolução.
   Consequência para o texto: a local dominance passa a ser reproduzida pelo próprio pacote, sem
   depender do protótipo IBM, o que resolve a ressalva 1 para esse resultado. A deriva regional
   mais rápida continua como desvio, e agora se sabe que ela não vem da dispersão. Uma hipótese
   não testada: com G constante alto, as populações ficam menores (228–316 indivíduos por
   mancha, contra 360 sem evolução e cerca de 370 adultos por mancha ocupada no IBM).
4. Não verifiquei se o mesmo problema de tradução (Nm com nascimentos dependentes de
   densidade) afeta a replicação de Urban & De Meester (2009). Vale conferir antes de reescrever
   P54/P69.

**Onde mexer**

| Local | Mudança de conteúdo |
|:--|:--|
| Table 2, L95 | Trocar a coluna Result: regional neutrality e local dominance reproduzidas na dispersão real deles (Nm = 0,5); a deriva regional mais rápida continua, e não vem da dispersão |
| P55, L114 | Reestruturar: o resultado de regional neutrality fica; a dispersão traduzida 20× mais alta explica a local dominance fraca; os mecanismos testados (loci, sexual, loteria, sobrevivência) passam a registro do que *não* explica |
| Fig. 3a e legenda (L116–121) | O painel (a) mostra G de 0 a 400 com Nm = 10 (`paper/figures.R`). Decidir se continua: ele mostra a regional neutrality, que segue válida. Talvez acrescentar as classes de manchas por m do IBM, ou as classes com Nm = 1 do motor populacional |
| P59, L123 | A conclusão "IBMs departed in ways explained only in part" muda para Leibold; Urban continua com três desvios. A tese de que os resultados dependem do regime de variância genética deixa de valer para Leibold |
| P69, L152 | Remover a afirmação de que a local dominance não foi reproduzida; o argumento sobre o que o nível de descrição faz ou não faz precisa ser refeito |
| P72, L158, 1ª limitação | A afirmação de que loci e reprodução sexuada seriam o que faltou é contrariada pelos testes. Ver também A3 |
| Nesting map (L103–108) | O `nesting-map.Rmd` foi corrigido no PR #204, mas o `nesting_map.png` não mudou. Conferir se a figura classifica Leibold como "partly" |

### A2. Dispersão no tempo e filtro de imigrantes com especiação

- **Texto:** P28 (L58), corrigido no PR #119, diz que as opções de tempo "do not yet work
  with speciation". P72, 3ª limitação: dispersão no tempo não funciona com especiação; o
  filtro de imigrantes não funciona com especiação nem com vários traits.
- **Mudou (0.10.0):**
  - `simulate_evolving_metacommunity()` aceita `dispersal_time`, `kernels` e `kernel_step`.
    Espécies novas herdam a emigração da mãe, e o gene flow segue o kernel de cada passo.
  - `immigrant_selection` funciona com vários traits (nicho gaussiano multivariado) e com
    especiação.
  - `kernel_group` (rotas por grupo de espécies) funciona com especiação; espécies novas ficam
    no grupo da mãe.
  - `niche_correlation()` funciona com evolução e com especiação.
- **Ressalva:** `mutation_var` continua recusado com `immigrant_selection`, tanto com vários
  traits quanto com especiação.
- **Onde mexer:** P28 (remover a restrição); P72 (a 3ª limitação vira apenas essa ressalva);
  Table 1, linha Time (acrescentar `kernel_group`, se couber).

### A3. Arquitetura genética: loci e reprodução sexuada agora existem

- **Texto:** Table 1, linha Genetic variance (L23), lista apenas G constante,
  `mutation_var` e `variance_selection`. P22 (L41) idem. P72, 1ª limitação: o motor "cannot
  represent the effects of a few loci of large effect, linkage, or sexual reproduction".
- **Mudou (0.12.0):**
  - `evolution_control(loci = )` dá poucos loci diploides de efeito aditivo grande. As
    frequências alélicas são acompanhadas por população e a seleção segue Wright (1937).
    Drift, gene flow, fundadores e loteria agem sobre as frequências, devolvidas em
    `allele_frequency`.
  - `variance_selection = "sexual"`: a redução de Bulmer (1971) como desequilíbrio de ligação,
    que a recombinação reduz à metade a cada geração (`linkage_disequilibrium`).
  - Correção de bug: `sample_individuals(source = "evolution")` e `maladaptation()` liam errado
    a variância com `mutation_var`. Quem usou isso antes da 0.12.0 precisa refazer. Conferir se
    alguma análise do manuscrito usava esse caminho: a de P32/P60 usa G constante, a princípio
    não.
- **Ressalvas:**
  - Linkage físico (recombinação entre loci ligados) não existe: os loci são livres.
  - No caso de Leibold, nem `loci` nem `"sexual"` produziram local dominance (ver A1).
- **Onde mexer:** Table 1 (L23); P22; P72, 1ª limitação, que muda de "não representa" para
  "representa de forma limitada" (sem linkage físico; fenótipo gaussiano continua sendo a
  base).

### A4. Ne: "not recovered in any design" já não é exato

- **Texto:** P72, 4ª limitação: "The effective size was not recovered in any design tested".
  P32/P60 tratam Ne/N como parâmetro de incômodo.
- **Mudou (0.12.0):**
  - `population_stats()` (estatísticas entre populações a partir de indivíduos;
    `data-raw/abc_identifiability.R`):
    - a variância dentro das populações tornou V_E recuperável (R² 0,72–0,96, contra
      0,15–0,45 só com as médias);
    - o R² de Ne/N subiu de 0,08–0,33 para 0,34–0,61, também com ótimos ancestrais
      desconhecidos;
    - o número de populações amostradas pesou mais que o número de indivíduos.
  - Reparametrização (`data-raw/abc_g_ne.R`, conferido contra o `.rds`):
    - G/(Ne/N): R² 0,92–0,96;
    - resposta à seleção G/(σ² + G + V_E): R² 0,89–0,94;
    - Ne/N sozinho: R² 0,29–0,61; o Ne/N implícito nas estimativas nunca foi melhor que a
      floresta própria.
    - **Ressalva que o NEWS omite:** nos casos com mutação, o parâmetro equivalente
      (V_m/Ne) teve R² 0,76–0,88, não 0,89–0,96.
  - `temporal_step` (`data-raw/abc_temporal_drift.R`): dez censos consecutivos subiram o R² de
    Ne/N em no máximo 0,07 (de 0,39 para 0,56). A estatística acompanhou G/(Ne(G + V_E))
    (Spearman 0,83).
- **Conclusão do próprio pacote:** os dados informam a intensidade da deriva (G/Ne), não Ne.
- **Onde mexer:** P72, 4ª limitação (Ne isolado continua mal identificado, mas a intensidade
  da deriva é recuperável); opcionalmente P60 e uma linha na Table 2.

### A5. Versão citada

- O texto e `_data.qmd` citam a v0.9.0. A última versão lançada é a 0.14.0
  (DOI 10.5281/zenodo.24691747). A Table 2 depende do PR #204 e do teste com Nm = 0,5; para citá-los, eles
  precisam estar numa versão lançada. O caminho é uma release 0.15.0 (ou a
  versão em que `simulate_individuals()` entrar), e essa release precisa do seu OK.
- Conferir também se o Fig 1, o nesting map e os scripts do manuscrito rodam iguais na versão
  nova (`paper/figures.R`).

---

## B. Ampliações que dialogam com a JBI (cabem só com cortes)

### B1. Camada de ABC (P29, L62; Table 1, linha Inference, L27)

Hoje o texto cobre `abc_table`, `abc_choose`, `abc_fit`, `abc_ppc`, `abc_recovery` e
`abc_cv`. Novidades em ordem de relevância para o texto:

| Função ou script | Resultado | Fonte |
|:--|:--|:--|
| `abc_calibrate()` (0.12.0) | Cobertura de intervalos de 50–95% dentro de 2 EP em 15/20 casos, contra 2/20 antes; intervalos conservadores até 30% mais estreitos. Ressalva: com uma estatística e folhas pequenas, os intervalos de 90–95% pararam em 87% | `data-raw/abc_recalibration.R` |
| `abc_sequential()` (0.12.0), ABC-SMC-RF de Dinh et al. 2025 | Intervalos de 90% 47% mais estreitos (toy), 27% para dispersão e 19% para largura de nicho; só nos parâmetros cujo posterior é muito mais estreito que o prior. Ressalva: com poucas simulações efetivas, cobertura de 0,85 na 4ª rodada (aviso abaixo de 50) | `data-raw/abc_sequential.R`, `_diagnostics.R` |
| `population_stats()` (0.12.0) | Ver A4; dá um guia de desenho amostral (mais populações > mais indivíduos) | `data-raw/abc_identifiability.R` |
| `summary_stats(niche_k, niche_dist_cor)` | R² do sinal filogenético do nicho (lambda) de 0 para 0,26 (30 spp.) e 0,34 (100 spp.); abaixo do critério de 0,5 | `data-raw/abc_lambda.R` |
| Árvore e paisagem variáveis | Emigração, competição, largura de nicho e detecção recuperadas (R² 0,82–0,99); lambda cai de 0,43–0,53 para 0,32 | `data-raw/abc_variable_design.R` |
| Blocos espaciais em `abc_cv()` | Resultado negativo: blocos rejeitaram o modelo errado só 1,1–1,9 ponto percentual mais vezes, abaixo do critério de 3 | `data-raw/abc_cv.R` |
| `seed_mean` por espécie | Colonização limitada lida como competição em metade dos dados simulados (até 89%); nos anuros, competição continuou escolhida | `data-raw/abc_colonisation.R` |
| Filtro conservado na filogenia | Não removeu o desajuste do MPD padronizado dos anuros; a competição continua escolhida | `data-raw/abc_conserved_filter.R` |
| NPE (0.13.0, piloto, `neuralsbi` fora das dependências) | Com ≥10.000 simulações, R² igual ou maior que ABC-RF e intervalos 8–47% mais estreitos, mas estreitos demais até recalibrar; não estimou Ne/N melhor | `data-raw/abc_npe_*.R` |

Sugestão de prioridade: `abc_calibrate` e `abc_sequential` na Table 1 e em P29;
`population_stats` em A4; os dois últimos itens que tocam a aplicação aos anuros (P34/P67) só se
a aplicação for reescrita. NPE e blocos espaciais ficam de fora.

### B2. Aplicação aos anuros (P34, L76; P67, L146)

- O GBIF download com DOI 10.15468/dl.g4gz8u permite citar o pool regional. As contagens
  diferem pouco das usadas (`data-raw/anurans_pool/README.md`). Isso cabe no Data
  Availability ou em P34, em poucas palavras.
- A identificação foi corrigida em 0.10.0: *Scinax tymbamirim*, antes *S. imbegue*. O nome não
  aparece nos `.qmd` nem em `figures.R`; os resultados de P67 podem mudar um pouco se forem
  refeitos com os dados atuais.
- `seed_mean` e o filtro conservado (B1) testam explicações alternativas ao resultado de P67.
  Isso só entra se P67 for ampliado.

### B3. Biogeografia (P28, P70)

- Redes de rios: `river_network()`, `landscape_river()`, `env_river()`, `river_covariance()`,
  `env_seasonal()` (0.10.0), mais o artigo "Persistence in river networks under a flood
  pulse", com cenários inspirados no Pantanal. Dialoga com a JBI e com o exemplo de pulso de
  inundação que P28 já cita.
- `env_space_time()`, `env_surrogates()` e `landscape_grid(n_axes, axis_cor)` são ferramentas
  de paisagem; uma menção na Table 1, linha Time, no máximo.
- Ressalva: o artigo dos rios é um estudo genérico com uma corrida por cenário. Não citar
  números dele sem conferir as réplicas.

---

## C. Fica para outro artigo

- Bloco I: `trophic_control()`, `adaptive_dynamics()`, `dormancy_control()`, Guariento et al.
  (2026), defesa ao longo de um gradiente de recursos (D5a falha, D5b passa).
- Livingston et al. (2017): replicação empírica exata, mas a simulação falhou (PRs #185 e
  #187). **Decisão sua:** se a Table 2 e o nesting map pretendem ser um registro das
  replicações, omitir uma replicação que falhou pode ser lido como seletivo. Uma linha na
  Table 2 resolveria.
- Bloco K: `trait_change()`, `wright()` e `kernel_sigma()`, urbanização, gradientes de
  seleção, calibração contra o PROCEED. Note que as taxas simuladas eram mais rápidas que 95–99%
  das empíricas. Isso não afeta o manuscrito, porque não usa esses artigos.
- Trabalho rOpenSci (srr, pkgcheck, goodpractice, validação de inputs, métodos `coef()` etc.):
  pode render uma frase em P71 ou no Data Availability, se houver espaço.

---

## Onde liberar palavras (sugestões, a decidir)

- P53–P55 e P59 encurtam se Leibold virar "reproduzido, com causa identificada", em vez do
  inventário de mecanismos que falharam. O inventário pode ir para o artigo do pacote, com
  link.
- P71, a lista de funções analíticas, pode encolher para uma frase, com remissão ao site.
- A 3ª limitação de P72 quase desaparece (A2).

## Antes de reescrever: pendências que não dependem do texto

1. PR #204 já no main. Falta `simulate_individuals()` em `R/` e uma
   release, se o IBM for citado como parte do pacote (a release precisa do seu OK).
2. ~~Rodar o motor populacional com a dispersão real de Leibold~~: feito; ver A1, ressalva 3.
3. Conferir se a tradução de Nm de Urban & De Meester (2009) tem o mesmo problema.
4. Acrescentar ao `.bib` o código de Leibold/Vanoverbeke (Zenodo 2280982) após conferir os
   metadados no Zenodo ou Crossref.
