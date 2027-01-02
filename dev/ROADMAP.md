# comdynamite: estado e próximos passos

Atualizado em 2027-01-01. Última versão publicada: 0.19.0 (tag `v0.19.0`, release, DOI
`10.5281/zenodo.25438534`), após a 0.18.0 (tag `v0.18.0`,
release, DOI `10.5281/zenodo.25108602`), a 0.17.0 (tag
`v0.17.0`, release, DOI `10.5281/zenodo.24958608`), a 0.16.0 (tag
`v0.16.0`, release, DOI `10.5281/zenodo.24947836`), a 0.15.0 (tag
`v0.15.0`, release, DOI `10.5281/zenodo.24754308`), a 0.14.0 (tag `v0.14.0`,
release, DOI `10.5281/zenodo.24691747`), a 0.13.0 (tag `v0.13.0`, release, DOI
`10.5281/zenodo.24668892`), a 0.12.0 (tag `v0.12.0`, release, DOI `10.5281/zenodo.24588970`),
a 0.11.0 (tag `v0.11.0`, release, DOI `10.5281/zenodo.24446713`), a 0.10.0 (tag `v0.10.0`,
release, DOI `10.5281/zenodo.24423302`) e a 0.9.0 (DOI `10.5281/zenodo.24341231`; DOI de
conceito `10.5281/zenodo.23993533`). Em preparação para o CRAN: 1.0.0 (`DESCRIPTION` com
`Version: 1.0.0` desde o PR #340; ainda sem tag `v1.0.0`).
Tags: `v0.1.0`, `v0.2.0`, `v0.5.0`, `v0.5.1`, `v0.5.2`, `v0.6.0` a `v0.6.3`, `v0.7.0`, `v0.8.0`,
`v0.9.0`, `v0.10.0`, `v0.11.0`, `v0.12.0`, `v0.13.0`, `v0.14.0`, `v0.15.0`, `v0.16.0`, `v0.17.0`, `v0.18.0` e `v0.19.0`.
O marco v0.3.0 fechou em 2026-11-07 e saiu na 0.6.2, sem tag `v0.3.0`.

## Próximos passos (2026-12-31)

000. **Depois da 0.19.0 (2026-12-20 a 2026-12-31), rumo à 1.0.0.**
   (i) *CRAN:* bloqueadores técnicos (2zzu, PR #300: sem `Remotes`, `treeshapesim` e `cmdstanr`
   em `Suggests` com `Additional_repositories`); check mais curto, reescrita das traduções do
   MATLAB em `node_contrasts()`, `node_test()`, `phylo_vector()` e `trait_partition()`, e nomes
   antigos removidos (PR #336); o rótulo de experimental sai de `dormancy_control()`,
   `trophic_control()`, `trophic_levels()`, `trophic_stats()`, `adaptive_dynamics()` e
   `dispersal_lineages()`, e a versão passa a 1.0.0 (PR #340). Testes independentes de
   ape >= 5.8, abcrf e ggplot2 < 3.5.0 (PR #325). `rhub` e `win-builder` sem
   problemas (2026-12-28, PRs #370 e #371). Faltam a submissão, a partir de 2027-01-07, quando o
   CRAN reabre, e a tag (seção v1.0.0).
   (ii) *Perguntas em aberto* (`dev/perguntas-em-aberto.md`): revisão de literatura com
   perguntas numeradas até a 33, refeita com os conectores (OpenAlex, Undermind) e ranqueada por risco e retorno
   (PRs #320, #326, #327); tema 11, resgate evolutivo; checklist do ecólogo virtual (PR #338);
   pergunta 32, assimetrias emergentes da especiação prolongada (PR #342, a partir de Scherrer,
   Janzen & Etienne 2026, preprint).
   (iii) *Ferramentas novas das perguntas:* `phylo_probabilities()` (pergunta 4, PRs #322 e
   #323); `coexistence_mechanisms()` com `evolution` (pergunta 10, PR #324); para a pergunta 27
   (plano em `dev/plano-pergunta-27.md`, PRs #328 e #330; issue #329, fechada):
   `counterfactual_control()`, `rescue_partition()` e `critical_rate()` (PR #331),
   `function_change()` e a partição pela norma de reação em `trait_change()` (PR #332), a
   partição Price–norma de reação com linhagens (`prn`, issue #333, PR #334), `initial_mean` em
   `evolution_control()` (PR #335) e `habitat_time` em `simulate_metacommunity()`,
   `mc_dynamics()` e `simulate_evolving_metacommunity()` (PR #337); para o pacote B (perguntas 2
   e 5): `summary_stats(internal = TRUE)`, com 12 estatísticas da estrutura interna (LCBD,
   SCBD, abundância × ocupação, nicho × ocupação), e os scripts `data-raw/abc_internal.R` e
   `data-raw/abc_visits.R` (PR #339).
   (iv) *DAMOCLES e funções experimentais* (2026-12-20 e 21): E1 a E5 de `trophic_control()`
   (com o E3 em três PRs, #308, #311 e #314), `trophic_levels()`/`trophic_stats()`,
   `adaptive_dynamics()` e `dispersal_lineages()` (2zzv a 2zzz; PRs #302, #304, #305, #316 a
   #318); E2 e checagens S6, S8 e S8b do DAMOCLES (PRs #306, #307, #309, #310, #312, #313,
   #315 e #319).
   (v) *Estudos rodados com a API congelada* (2026-12-29 a 2027-01-01): pacote B e modelos auxiliares do ABC
   (2zzzm e 2zzzn, PRs #373 e #375); validação da curva de PCPS (2zzzo, PR #374); detecção com sinal
   filogenético e teste t do SES entre sítios (2zzzp e 2zzzq, PRs #377 a #379); pergunta 23 (2zzzr, PR
   #380); pergunta 10 e extensões (2zzzs e 2zzzt, PRs #383 e #384); pacote A, monopolização (2zzzu, PR
   #385), com as comparações empíricas da 7 (2zzzv, PR #387) e da 16 (2zzzw, PR #388), e o sinal da
   cabeceira (2zzzx, PR #389) e o mecanismo por trás dele (2zzzy, PR
   #390); a teoria da diluição genética (2zzzz, PR #391) e suas
   extensões (2zzzza, PR #392), com o mapa da inversão de sinal (2zzzzb, PR #393) e a robustez dele (2zzzzc, PR #394).
   A diluição genética saiu do pacote: ver a nota em 2zzzz.
   **Abertos, em ordem sugerida:** submissão ao CRAN e tag `v1.0.0`; extensões do pacote B
   (rodado em 2026-12-29, 2zzzm; as estatísticas de modelos auxiliares, bloco C, xiv, também,
   2zzzn); o E6 das funções que perderam o rótulo conta a partir da 1.0.0. A pergunta 27 já teve
   as fases 0 a 3, a H4 e a sensibilidade às definições rodadas (2026-12-25 a 28, resultados em
   `dev/plano-pergunta-27.md`); restam a escrita (fase 4) e, como extensão, um bloco com variância
   genética dinâmica.
   **Estudos em aberto que não mexem em `R/` nem na API, por prioridade (2026-12-31).** Ordem pelo
   escore de `dev/perguntas-em-aberto.md`; desempates e itens sem escore por julgamento nosso. Já
   rodadas e fora da lista: 2 e 5 (2zzzm), 4 (2zzzp), 10 (2zzzs e 2zzzt), 23 (2zzzr) e as
   simulações do pacote A, 16, 13, 30 e 7 (2zzzu), as comparações empíricas da 7 (2zzzv) e da 16
   (2zzzw), o sinal da cabeceira (2zzzx) e o seu mecanismo (2zzzy).
   *Média:* 5 com detecção variável entre espécies, com 29 (transferência entre paisagens) e 6
   (emigração temporária) no mesmo artigo; 33, papel e detecção de espécies quase neutras (nova,
   sem escore; divide simulações com a 8); 8, neutralidade evoluída; 3, modelo errado; 18,
   hierarquia de aptidão; 14, modo de dispersão em rios (o mecanismo que ficou aberto em 2zzzx foi
   respondido em 2zzzy); 21, persistência e especiação; 15,
   piloto de cheias; 32, especiação prolongada; continuação da 23 (pool externo grande e constante, poder
   do `damocles_test()` com vários sítios, e por que `point` lento e `full` superestimam as taxas).
   *Baixa:* o resto da 1 (séries curtas; as estatísticas já foram testadas em 2zzzm e 2zzzn); o
   bloco de variância dinâmica da 27; DAMOCLES S5 (só falta o ajuste com blocos desiguais), S7
   (incerteza da árvore) e a escala da Mata Atlântica; a deriva regional com G constante, H-U2 e
   H-U7 (00, v); posterior conjunto por cópula (bloco C, xv); comparação com gen3sis e MESS;
   perguntas 9, 11, 12, 17, 19, 20, 24, 25, 26, 28 e 31.
   *Só escrita:* 27, fase 4 (artigo de métodos ou de teoria); bloco J, o artigo-vitrine do site.

00. **Motores individual e de populações depois da 0.16.0 (levantamento de 2026-12-07).**
   Itens abertos reunidos de 2zl a 2zv, em ordem sugerida. Os três primeiros formam um marco
   pequeno (0.17.0); os outros são perguntas de pesquisa ou opções sob demanda.
   (i) *Canalização nas funções de médias:* feito em 2026-12-07 (2zw, PR #244);
   `maladaptation()`, `trait_change()` e `sample_individuals()` das médias somam o offset de
   canalização à parte não herdável e escalam a variância por (1 − κ)².
   (ii) *Loteria com vários traits no motor de populações:* feito em 2026-12-07 (2zx);
   cada passo da loteria tem o análogo multivariado, e o T2 original de 2zu passa.
   (iii) *`capacity` por sítio e seleção de viabilidade soft no motor individual:* feito em
   2026-12-07 (2zy); `capacity` aceita valores por sítio e passo, e
   `recruitment = "soft_viability"` preenche os microsítios por sorteio ponderado pela fitness.
   (iv) *`"two_class"` com seleção fraca:* investigado em 2026-12-07 (2zz); a hipótese das
   linhagens de imigrantes explica só parte da lacuna, nenhuma opção simples a fecha e o
   código fica como está (limite documentado em `evolution_control()`).
   (v) *Abertos do Bloco L* (0b): a causa da deriva regional mais rápida do motor de
   populações com G constante, e H-U2 (falha por pouco, 0,747) e H-U7 de Urban & De Meester
   (2009) no motor individual.
   (vi) *Modelo infinitesimal com endogamia* (Barton, Etheridge & Véber 2017; 2zs): só se os
   loci ficarem caros, por exemplo com populações muito grandes.
   Fechados desde o levantamento anterior: o excesso da covariância realizada (2zt) e a opção
   de duas classes para os imigrantes (2zu).
0. **0.19.0 em 2026-12-20** (tag `v0.19.0`; release no GitHub em 2026-12-20, DOI
   `10.5281/zenodo.25438534`): o caminho de `dormancy_control()` pelos critérios do artigo de funções
   experimentais (2zzm a 2zzt, PRs #285 a #297): os critérios E1 a E6, `env_cue` e
   `germination_min`, a validação do storage effect e `storage_effect()`, as Conventions (E5),
   seleção de hábitat com banco (E3a), evolução com banco nas fases 1 e 2 (E3b e E3c) e a rodada
   2 da replicação de Wisnoski & Shoemaker (E4). E1 a E5 cumpridos; o E6 conta a partir desta
   release. Também: `step_availability` e `record = "visits"` em `observe_detection()` (#283,
   #286), `ses_mpd` e `ses_mntd` mais rápidos (#293), workers na vignette de ABC (#294) e a
   citação do preprint (#291). Função nova: `storage_effect()`.
0a. **0.18.0 em 2026-12-11** (tag `v0.18.0`; release no GitHub em 2026-12-11, DOI
   `10.5281/zenodo.25108602`): as issues #270 a #274, da análise temporal de
   anfíbios (2zzk, PRs #275 a #279): `availability` e `visits` por passo ou por sítio e passo
   em `observe_detection()`, estatísticas temporais de incidência em `summary_stats()` (pares
   de passos, linha de base entre observações do mesmo passo, trajetórias), `temporal_null()`
   e `draw_trait_means()`. Também, depois da 0.17.0: o ABC de anuros com nicho em evolução
   (2zza), o ABC conjunto em duas escalas (2zzb), o modelo unificado de Benício, etapas 0, 0b
   e 1 (2zzc a 2zze), o apêndice S1 do treeshapesim (2zzf), o nulo de forma da árvore (2zzg),
   o modelo de Durães et al. (2016) e a equivalência com o código publicado (2zzh e 2zzi,
   com `microsite_draw` e `stage_kernels`), `neutral_correlograms()` (2zzj) e o manuscrito v2
   submetido ao JBI. Funções novas: `temporal_null()`, `draw_trait_means()`,
   `neutral_correlograms()` e `plot_neutral_correlograms()`.
0b. **0.17.0 em 2026-12-07** (tag `v0.17.0`; release no GitHub em 2026-12-07, DOI
   `10.5281/zenodo.24958608`): o marco dos itens 00 (i) a (iii), mais o (iv).
   Canalização nas funções de médias (2zw, PR #244); loteria com vários traits no motor de
   populações (2zx, PR #246); `capacity` por sítio e passo e `recruitment = "soft_viability"`
   no motor individual (2zy, PR #248); a investigação de `"two_class"` com seleção fraca, que
   documenta o limite e mantém o código (2zz, PR #250). Também os artigos do site enxutos (29
   para 16 páginas, PR #247). Sem funções novas.
0c. **0.16.0 em 2026-12-07** (tag `v0.16.0`; release no GitHub em 2026-12-07, DOI
   `10.5281/zenodo.24947836`): os itens C1 a C9 do motor individual para o
   segundo piloto do IBM do capítulo 1 do Marcos (variância fenotípica dentro das poças;
   2zv, issues #225 a #233, PRs #234 a #240): recrutamento por viabilidade, escalas da
   seleção, da variância ambiental e do número de microsítios por sítio e passo, plasticidade
   natal, `natal_site` nos snapshots e `loci_effects_for_G()`, canalização,
   `sample_individuals(source = "snapshot")` e erro de medida com sessões por grupos de
   sítios. Função nova: `loci_effects_for_G()`. Também, depois da 0.15.0: o Bloco I, item (b),
   seleção de habitat e evolução da propensão a dispersar (McPeek, Resetarits & Holt 2024),
   com o motor validado (2zp, PR #217) e a réplica do desenho do artigo (2zq, PR #218, R0 a R3
   passam); o motor individual com ambiente no tempo, plasticidade (de desenvolvimento, o
   padrão, ou lábil), vários traits e loci pleiotrópicos (2zr, PR #219, V0 a V8 passam); e a
   convergência da erosão de G com o número de loci (2zs, PR #220, 20 loci bastam); o excesso
   da covariância realizada sobre a gênica, explicado como viés do estimador gênico,
   2N/(2N − 1) (2zt, PR #223); e `immigrant_selection = "two_class"` no motor de populações
   (2zu, PR #224), porque a fusão de imigrantes e residentes antes da seleção subestima a
   divergência de equilíbrio em até 2,4 vezes com ótimos distantes e, com Beverton-Holt, faz
   um sítio virar sumidouro. Os itens abertos estão em 00.
0d. **0.15.0 em 2026-12-02** (tag `v0.15.0`; release no GitHub em 2026-12-02, DOI
   `10.5281/zenodo.24754308`): fecha o Bloco L, motor individual (IBM), com
   o protótipo em R puro e a validação (2zb a 2zf, PRs #200 a #204), o motor de populações com
   a dispersão realizada de Leibold et al. (2019) (2zg, PR #207), `simulate_individuals()` e
   `individual_control()` em `R/` (2zh, PR #206), o estudo de Urban & De Meester (2009) no motor
   individual (2zj, PR #208), os gradientes de seleção com a aptidão realizada (2zl, PR #211) e
   o estudo de Leibold et al. (2019) no motor individual (2zn, PR #214). Também: os testes
   preditivos de Livingston et al. (2017), réplica fechada como parcial (2zi, 2zk e 2zm; PRs
   #209, #210 e #212), com `interference` em `trophic_control()`, e o teste da escala espacial
   da dispersão depois do D5 (2zo, PR #213). Funções novas:
   `simulate_individuals()` e `individual_control()`. Abertos do L: a causa da deriva regional
   mais rápida do motor de populações com G constante, e H-U2 e H-U7 de Urban & De Meester
   (2009). pkgcheck rodado no main antes do release.
0e. **0.14.0 em 2026-11-30** (tag `v0.14.0`; release no GitHub em 2026-11-30, DOI
   `10.5281/zenodo.24691747`): fecha o Bloco K (projeto FUNDECT/CNPq), com o
   gradiente de urbanização (PR #192), os gradientes de seleção (PR #194), o desenho de campo
   (PR #195), `wright()` e `kernel_sigma()` com o estudo do wright (PR #196) e a calibração das
   taxas com o PROCEED v6.2 (PR #197), ver 2w a 2za. Funções novas: `wright()` e
   `kernel_sigma()`. Abertos do K: a variante contínua do wright, o porquê do H4 e um custo
   fixo por população no desenho de campo.
0f. **0.13.0 em 2026-11-29** (tag `v0.13.0`; release no GitHub em 2026-11-29, DOI
   `10.5281/zenodo.24668892`): fecha o bloco I (metacomunidades multitróficas),
   com `trophic_control()` (PR #184), `dormancy_control()` (PR #186), `trait_attack` e
   `adaptive_dynamics()` (PR #188), `trophic_levels()` e `trophic_stats()` (PR #191), além de
   `trait_change()` do bloco K, item (i) (PR #183), e os estudos e artigos em `data-raw` e no
   site (ver 2n a 2v). Seguem abertos: os dois itens de depois do D5 e a interface geral de
   teias.
0g. **0.12.0 em 2026-11-26** (tag `v0.12.0`; release no GitHub em 2026-11-27, DOI
   `10.5281/zenodo.24588970`): fecha o bloco C (inferência por ABC: robustez),
   itens (i) a (v) e (vii) a (xii), com `abc_calibrate()` (PR #179), `abc_sequential()` (PR
   #180), `temporal_step` em `population_stats()` (PR #177), o DOI de download do GBIF para os
   pools de `anurans` (PR #175) e os estudos em `data-raw` (ver 2a a 2l). Fora da 0.12.0:
   (xiii) neural posterior estimation, piloto feito depois da tag (ver 2m) com o `neuralsbi`
   (CRAN, MIT, NPE em R com `torch`) sobre as tabelas já simuladas; o `NeuralEstimators` (GPL,
   exige Julia) fica de fora; (vi) likelihood sintética por sítio para PSIS-LOO, adiada sem data. Próximo
   marco de código: `abc_npe()` (decidido em 2026-11-27; ver 2m), depois do bloco K, item
   (i), feito em 2026-11-27 (`trait_change()`, ver 2n).
0h. **0.11.0 em 2026-11-22** (tag `v0.11.0`): fecha os padrões do rOpenSci. Todos os padrões
   aplicáveis do `srr` documentados (blocos A a D, PRs #150 a #153), com as tags também nos
   arquivos de teste, e o pkgcheck local sem falhas nos checks principais (PR #155). Restam só
   avisos de estilo do goodpractice. Release no GitHub com DOI `10.5281/zenodo.24446713`. A
   submissão continua adiada (ver 1b).
   Depois da tag, na 0.11.0.9000: o workflow do pkgcheck no GitHub voltou a funcionar (PR #159,
   script próprio `.github/pkgcheck.R` na imagem da action, que contorna o erro do resumo de
   pkgcheck-action #77; roda à mão, uns 40 min) e o goodpractice passou nos checks de tamanho
   (até 50 linhas) e de complexidade (até 15) das funções (PR #158). Cerca de 105 funções em
   43 arquivos foram divididas em auxiliares internas, sem mudança de comportamento (resultado,
   mensagens e sequência de sorteios idênticos em comparações golden), e os testes seguem o
   estilo do lintr (888 `expect_identical()`). Ficam de propósito: as 307 comparações de ponto
   flutuante em `expect_equal()`, as linhas acima de 80 colunas (o pacote usa 100) e
   `shift_tree_once()` cerca de 25% mais lenta (interna, só em `data-raw`).
1. **0.10.0 em 2026-11-21** (tag `v0.10.0`): fecha o bloco A (nulos com borda e
   `env_surrogates()`, gerador de Thompson et al. 2020, competição por traits, nicho com eixos
   correlacionados, dispersão no tempo, tempo desde a mudança, ambiente sazonal e redes
   fluviais, dispersão e tolerância a distúrbio por espécie ou grupo) e traz o artigo de
   persistência em redes fluviais com os cenários do Pantanal. Release no GitHub com DOI
   `10.5281/zenodo.24423302`. As duas pendências do bloco A entraram antes da tag: nicho
   correlacionado com `evolution` e com especiação (item 4) e `kernel_group` no motor evolutivo
   e com seleção de imigrantes ou vários traços (item 8). Restam decisões menores: `sigma = 0`
   com correlação e a fissão por distância pelo kernel do grupo. Próximo marco de código: a
   escolher entre os blocos B a J.
   A 0.9.0 saiu em 2026-11-18 (tag `v0.9.0`, release, DOI `10.5281/zenodo.24341231`).
1b. **Padrões do rOpenSci (auditoria de 2026-11-21).** O pacote entra pela via de software
   estatístico (categorias EA, RE e BS, 206 padrões a anotar com `srr`). Fase 1 (correções
   rápidas: CONTRIBUTING, código de conduta, ORCID, badge, WORDLIST, `.lintr`, pkgcheck no CI,
   falhas do pkgcheck) na 0.10.0.9000. Fase 2 (atribuição do código derivado de MATLAB) no PR #142, com o
   e-mail aos autores enviado em 2026-11-21; mensagens de citação dos artigos originais no
   PR #147, a pedido de um dos autores. Fase 3 (validação de entradas) no PR #143 e fase 4
   (suíte estendida de testes) no PR #144. Fase 5, anotação `srr`, começou em 2026-11-22
   (branch `srr-anotacao`). A consulta prévia aos editores fica para depois da decisão do JBI
   e de alguns meses de histórico estável: em 2026-11-22 o rOpenSci pôs o lagprotest em
   espera (ropensci/software-review#829) por ter o repositório novo demais, e o comdynamite
   tem o mesmo problema (primeiro commit em 2026-11-05).
   Fase 4 (testes estendidos, `tests/testthat/test-extended-*.R`, PR #144) achou quatro
   problemas, tratados no PR seguinte: (a) intervalos do ABC-RF aproximados (propriedade do
   método; ajuda corrigida, `min_node_size` novo); o critério de "recuperável" dos scripts
   `data-raw/abc_*.R` e dos pilotos perdeu o teto de 95% de cobertura (R2 >= 0,5 e cobertura
   >= 85%, coluna `conservative` acima de 95%), aplicado aos rds salvos sem rodar de novo por
   `data-raw/abc_criterion_update.R`: 26 linhas passaram a recuperáveis, todas com R2 >= 0,64;
   o artigo do JBI descreve o critério antigo e já diz que ele falhou por excesso de
   cobertura, então só mudar o texto se a revisão pedir; (b) teste da média de
   `tstats_summary()`: corrigido (nulos de T_IC.IR e T_PC.PR permutam a região inteira); (c)
   T_PC.PR: o nulo publicado dá ~80% de sítios "altos" falsos quando o tamanho das populações
   varia entre sítios; `null_pc = "populations"` evita isso e virou o padrão (decidido em 2026-11-21);
   `community_index()` sorteava cada sítio da região de forma independente: os nulos regionais
   agora permutam a região inteira (a distribuição de cada sítio não muda); (d)
   `trait_flex()`: propriedade do método (atenuação e teste conservador com turnover), ajuda
   corrigida. Também resolvidos: sinal dos autovetores de `phylo_vector()` e
   `phylo_eigenvectors()` fixado (maior valor absoluto positivo; o sinal trocava no Windows) e
   exemplo de `damocles_partition_test()` reduzido (o custo está no ajuste; acelerar
   `damocles_prune()` fica como ideia).
2. **Preprint reescrito para a 0.9.0** (PR #112, mesclado em 2026-11-18, cb65a09): preprint
   postado e artigo submetido ao Journal of Biogeography (Methods and Tools, double blind) em
   2026-11-18. Os arquivos renderizados ficam no Box (`Meus Artigos/2026 - comdynamite JBI`),
   fora do git. O DOI do preprint (`10.32942/X2PH68`) está em `inst/CITATION` e no README.
   As limitações resolvíveis do manuscrito entraram nos blocos A, B, C e H (ver "Limitações do
   manuscrito" abaixo), para que a revisão já encontre parte delas feitas.
2b. **Bloco C (viii) feito em 2026-11-23** (branch `abc-identifiability`): `population_stats()`
   exportada (variância dentro das populações, divergência tipo QST, semivariâncias por
   distância, relação com o tamanho populacional e mudança temporal das médias) e estudo em
   `data-raw/abc_identifiability.R` (8 casos, 10.000 simulações cada). V_E passa a ser
   recuperado (R² 0,72 a 0,96, contra 0,15 a 0,45 só com as médias); Ne/N sobe de 0,08 a 0,33
   para 0,34 a 0,61 e atinge o critério em 4 dos 8 casos no desenho mais rico; ótimos
   desconhecidos não pioram G nem Ne/N. Guia de desenho amostral na `vignette("abc")`. O texto
   da quarta limitação do manuscrito fica como está até a revisão da revista voltar.
2c. **Bloco C (i) fechado em 2026-11-23, com resultado parcial** (branch `block-c-lambda`):
   `summary_stats()` ganha `niche_k` e `niche_dist_cor`, sinal filogenético da posição de nicho
   realizada, só com dados observáveis. `lambda` sobe de R² 0 para 0,26 (30 espécies, 25
   sítios) e 0,34 (100 espécies, 100 sítios) com abundâncias, perto do teto dado pelo K dos
   ótimos simulados (0,40 e 0,37); com incidência, 0,05 e 0,17. Nenhuma vista passa no
   critério. O ABC dos anuros não foi refeito. Seguem, no bloco C: (iv), (v); (ix)
   e (x) são a continuação natural para Ne.
2d. **Bloco C (ii) fechado em 2026-11-24** (branch `block-c-conserved-filter`): filtro urbano
   conservado na filogenia nos anuros (`data-raw/abc_conserved_filter.R`). O filtro conservado
   não corrige a falha do MPD (sob competição com filtro conservado, escolhido com 0,82, p =
   0,016 em Campo Grande), a competição continua escolhida (497 de 500 votos) e os dois filtros
   quase não se distinguem (cerca de 30% de confusão; `lambda_filter` com R² 0,06). Poder do
   PPC no MPD contra filtro conservado sem competição: 23% a 39%, contra 4% sob o modelo certo;
   MNTD sem poder. A escolha da vignette não confunde filtro conservado com competição (199 de
   200). Próxima hipótese para a falha do MPD: (iii), colonização limitada.
2e. **Bloco C (iii) fechado em 2026-11-24** (branch `block-c-colonisation`): colonização
   limitada a partir da região (`data-raw/abc_colonisation.R`; `seed_mean` por espécie em
   `simulate_metacommunity()`). Sem competição, a colonização limitada é lida como competição
   pela escolha da vignette em 103 de 199 casos (13% com região homogênea, 89% com região
   desigual); com os quatro modelos, só 10 de 199. PPC no MPD: 25% a 43%, contra 2% a 4%. Nos
   anuros, competição ainda escolhida (454 de 500 votos; competição com colonização limitada,
   0,60), `inter_max` menor (0,35 [0,11–0,72] contra 0,57) e MPD menos desajustado (p = 0,04 e
   0,08). Parâmetros da colonização mal recuperados (R² 0,12 e 0,37; `lambda_region` nada).
   O MPD observado agora é a média de 100 conjuntos de sorteios do nulo, com semente
   (`data-raw/abc_anurans.R`); um único conjunto variava até 0,3. O ABC principal da vignette
   (`vignettes/abc.rds`) ainda usa o valor de uma rodada sem semente. Seguem, no bloco C: (iv),
   (v).
2f. **Bloco C (iv) fechado em 2026-11-24, critério não atingido** (branch `block-c-block-cv`):
   validação cruzada por blocos em grade maior e sem toro (`data-raw/abc_cv.R` com `SIDE` e
   `TORUS`; fatorial 5×5 ou 10×10, com ou sem toro, 10 mil simulações, 5 folds, 100 conjuntos
   certos e 100 errados cada; `data-raw/abc_cv_<lado>_<torus|flat>.rds`, sem as tabelas). Rejeição
   do modelo errado, blocos menos aleatórios, pareada: 5×5 com toro +0,3 pp [−0,4; 1,1], sem
   toro +0,1 [−0,7; 1,0]; 10×10 com toro +1,1 [0,4; 1,8], sem toro +1,9 [1,3; 2,6], abaixo dos
   3 pp do critério. O tamanho da grade pesa mais que o toro. Com o modelo certo, os blocos
   também rejeitam um pouco mais (1,8% contra 1,2% na 10×10 sem toro; cobertura 0,958 contra
   0,970), então parte da vantagem é só menor conservadorismo. Ganho concentrado em
   `evenness_regional` e `sad_sd`; perda em `trait_env` e `decay`. O 5×5 com toro refeito com as
   estatísticas atuais repete o de 2026-11-11 (10,0% contra 9,7%) e substitui `abc_cv.rds`.
   Conclusão: blocos não fazem mal e ajudam pouco em paisagens grandes; a vignette os mantém
   pela lógica de Roberts et al. (2017), sem prometer ganho de poder. Segue, no bloco C: (v).
2g. **Bloco C (v) fechado em 2026-11-24** (branch `block-c-variable-design`): árvore e paisagem
   variando entre simulações, com e sem detecção imperfeita (`data-raw/abc_variable_design.R`;
   desenho de `abc_detection.R`, 30 espécies, grade 5×5, 20 mil simulações e 200
   pseudo-observações por tabela). R² com desenho fixo / variando: `log_dispersal` 0,99 / 0,99
   (com detecção 0,97 / 0,97), `inter_max` 0,88 / 0,88 (0,86 / 0,86), `sigma_mean` 0,93 / 0,88
   (0,92 / 0,82), `lambda` 0,43 / 0,33 (0,53 / 0,32), `log_detection` 0,97 / 0,97; coberturas de
   0,89 a 0,985. Os descritores do desenho (média e desvio das distâncias filogenéticas da árvore,
   I de Moran do ambiente) não recuperam `lambda` (0,34 e 0,36), e o erro quase não se
   correlaciona com eles (1 de 27 testes com p < 0,05, ρ = −0,14). Conclusão: os estudos de
   recuperação com uma árvore valem em geral para dispersão, competição, largura de nicho e
   detecção, mas são um pouco otimistas para `lambda`, que já ficava no limite com uma árvore
   (0,43 a 0,53; 0,45 em `abc_detection.R`). Ressalvas: o I de Moran quase não varia entre
   grades 5×5 em toro (0,10 a 0,12), então só o arranjo do ambiente variou; as duas tabelas
   variáveis compartilham os desenhos, deslocados uma linha (sementes 6003 e 6004). Seguem, no
   bloco C: (ix) a (xiii); (vi) e (vii) são de baixa prioridade ou dependem da conta do usuário.
2h. **Bloco C (ix) fechado em 2026-11-25** (branch `block-c-g-ne`): reparametrização de G e Ne
   (`data-raw/abc_g_ne.R`, que refaz as tabelas do (viii) com as mesmas sementes; R² de `log_G` e
   `log_ne_ratio` idênticos aos do (viii)). G/(Ne/N): R² 0,92 a 0,96; resposta à seleção
   G/(σ² + G + V_E): 0,89 a 0,94; V_m·Ne/N com mutação: 0,76 a 0,88 (V_m sozinho, 0,82 a 0,91);
   Ne/N: 0,29 a 0,61; coberturas de 0,90 a 0,99. Ne/N implícito (estimativa de `log_G` menos a de
   `log_G_ne`, ou de `log_Vm_ne` menos a de `log_Vm`) nunca melhor que a floresta direta (−0,01 a
   −0,15 de R²). Conclusão: a hipótese se confirma em parte; os dados informam G e a intensidade
   da deriva, não Ne, e reparametrizar não recupera Ne, já que o erro dele soma os erros
   residuais de G e de G/Ne, cujas amplitudes são maiores (interpretação nossa). Ne pede
   informação externa sobre G ou dados temporais: (x).
2i. **Bloco C (vii) fechado em 2026-11-25:** download do GBIF com DOI 10.15468/dl.g4gz8u
   (`data-raw/anurans_pool/06_download.R`, conta do usuário; 115.216 registros, contra 115.023
   nas consultas de 11/11). Contagens por espécie e ecorregião iguais às do `pools.csv` em 1.296
   de 1.427 pares; nenhuma espécie mudaria de pool (três passam agora do corte de três registros
   na ecorregião, mas nenhuma tem registro a até 200 km e modo lêntico ao mesmo tempo; o registro
   de *Rhinella arenarum* no Cerrado é um espécime de 1980 de MG, provavelmente mal
   identificado; correção de 2026-11-25). Pools não refeitos;
   DOI citado em `?anurans` e no README dos pools. Seguem, no bloco C: (x) a (xiii); (vi) de
   baixa prioridade.
2j. **Bloco C (x) fechado em 2026-11-25, critério não atingido** (branch
   `block-c-temporal-drift`): `population_stats()` ganha `temporal_step` e
   `temporal_step_slope` (mudança quadrática das médias entre levantamentos consecutivos,
   corrigida pela amostragem, por unidade de tempo e relativa à variância dentro das
   populações). Em `data-raw/abc_temporal_drift.R` (simulador do (viii), ótimos desconhecidos,
   quatro casos, 10 mil simulações), R² de Ne/N com 1 levantamento / 2 levantamentos (350, 400) /
   10 consecutivos (391–400) com 10 indivíduos / com 30: estático e G constante 0,44 / 0,56 /
   0,56 / 0,56; aquecimento e G constante 0,46 / 0,50 / 0,54 / 0,53; estático com mutação
   0,44 / 0,44 / 0,50 / 0,51; aquecimento com mutação 0,36 / 0,35 / 0,39 / 0,39. Ganho de 0,00 a
   0,07 sobre dois levantamentos, abaixo dos 0,10 do critério, como previsto antes de rodar: a
   deriva por geração também depende de G/Ne (`temporal_step` correlaciona 0,83 com
   G/(Ne(G+V_E)) e −0,40 com Ne/N). G/Ne melhora pouco (0,94–0,95). Conclusão: médias, mesmo
   repetidas no tempo, não separam Ne de G; Ne exige informação independente sobre G ou dados
   genéticos neutros (interpretação nossa). A recomendação "survey twice if Ne matters" da
   `vignette("abc")` foi revista depois (PR #178). Seguem, no bloco C: (xi) a (xiii); (vi) de
   baixa prioridade.
2k. **Bloco C (xi) fechado em 2026-11-25, critério atingido em parte** (branch
   `block-c-recalibration`): `abc_calibrate()` e `predict(calibration = )`, recalibração global
   pelo PIT do valor verdadeiro em simulações fora do ajuste (Prangle et al. 2014; versão global
   de Rodrigues, Prangle & Sisson 2018, doi:10.1016/j.csda.2018.04.004). Em
   `data-raw/abc_recalibration.R` (tabela de `abc_recovery.rds`, 10 mil para treino, 500 para
   calibração, cerca de 1.000 para teste; e tabela de brinquedo com uma estatística), cobertura
   dentro de 2 EP do nível em 15 de 20 casos, contra 2 de 20 antes. Caso conservador, a 90%:
   `log_dispersal` 0,976 → 0,900 (largura 0,48 → 0,34), `sigma_mean` 0,943 → 0,907, `lambda`
   0,924 → 0,894, `inter_max` 0,943 → 0,877 (corrigido além da conta; na calibração a cobertura
   nominal foi 0,960, ruído de 500 simulações, interpretação nossa). Caso estreito: 0,33 → 0,52 a
   50%, 0,56 → 0,80 a 80%, mas 0,871 a 90% e a 95%, porque em 13% das simulações a verdade fica
   fora de todas as simulações da folha; remédio: `min_node_size` maior. Ideia para depois: a
   versão local, com pesos por proximidade. Seguem, no bloco C: (xii) e (xiii); (vi) de baixa
   prioridade.
2l. **Bloco C (xii) fechado em 2026-11-26, critério atingido em parte** (branch
   `block-c-sequential`): `abc_sequential()`, o ABC-SMC-RF de Dinh et al. (2025,
   doi:10.1007/s11222-025-10748-x; Algoritmo 7, conferido no PDF publicado), com kernel normal
   de duas vezes a variância ponderada (Beaumont et al. 2009, doi:10.1093/biomet/asp052),
   pesos da floresta vezes prior sobre a densidade da proposta, e uma floresta por rodada só com
   as simulações da rodada. Em `data-raw/abc_sequential.R`, a 90%, quatro rodadas contra uma
   rodada com o mesmo total. Brinquedo (200 pseudo-observações, 4 × 1.000 contra 4.000): `a`
   (prior bem mais largo que o posterior) largura 0,94 → 0,50 (exata 0,33), cobertura 0,97 →
   0,85 (0,99, 0,905, 0,90, 0,85 nas rodadas 1 a 4); `b` (posterior quase tão largo quanto o
   prior) 2,32 → 2,11, cobertura 0,82 → 0,81. Comunidade (desenho de `abc_recovery.R`, 20
   pseudo-observações, 2.000 da tabela mais 3 × 2.000 contra 8.000): `log_dispersal` 0,57 →
   0,42 (−27%), `sigma_mean` 8,2 → 6,7 (−19%), `inter_max` −3%, `lambda` 0%; cobertura de 0,85
   ou mais em todos; ESS 117 a 161. Diagnóstico em `data-raw/abc_sequential_diagnostics.R`
   (brinquedo, rodada 4, cobertura a 90% de `a`): pesos exatos no mesmo SMC 0,92, então a
   proposta e os pesos de importância estão certos; sem a correção de importância 0,82; um
   parâmetro com uma estatística de ruído 0,86; `min_node_size` 50 0,985 com largura 3,0;
   kernel de 4, 8 e 16 vezes a variância 0,85, 0,885 e 0,935 com larguras 0,51, 0,80 e 1,07;
   recalibração local da última rodada 0,845 (corrige `b`, 0,80 → 0,865, não `a`). Leitura
   nossa: o posterior da floresta se apoia em cerca de 14 simulações efetivas, seu erro de
   posição segue a dispersão da tabela e não a largura do posterior, e as rodadas o acumulam
   (verdade fora de todas as partículas com peso em 6% dos casos na rodada 4, contra 2,5% com
   pesos exatos); estreitar e perder cobertura são o mesmo fenômeno. Ficou: aviso quando a
   última rodada tem menos de 50 simulações efetivas, ESS por rodada no `print()`, e a
   documentação recomenda comparar as rodadas. Ideia para depois: recalibração local que trate
   também a posição. Bloco C fechado na 0.12.0, com (vi) adiado e (xiii) em piloto.
2m. **Bloco C (xiii), piloto de NPE feito em 2026-11-27, critério atingido** (branch
   `block-c-npe-pilot`): `data-raw/abc_npe_pilot.R` e `data-raw/abc_npe_tests.R`, NPE do
   `neuralsbi` 0.3.2 (fluxo autorregressivo mascarado, MAF, com `torch`) contra o ABC-RF, com as
   mesmas simulações e as mesmas 200 pseudo-observações, sem simulação nova: o brinquedo do
   (xii), a tabela de `abc_recovery.rds` e as tabelas de G constante de
   `abc_temporal_drift.R` (amostragem `surveys2`, oito parâmetros no posterior conjunto). Piloto,
   a 90%: brinquedo `a` largura 0,35 contra 1,04 do RF (exata 0,33), cobertura 0,90; comunidade
   com 50 mil, R² igual ou maior que o do RF (`log_dispersal` 0,991 contra 0,983, `sigma_mean`
   0,951 contra 0,930) e intervalos 8% a 47% mais estreitos, cobertura 0,87 a 0,93; G/Ne,
   `log(G/Ne)` das amostras conjuntas com R² 0,948 e 0,942 contra 0,933 e 0,943 da floresta
   direta, correlação posterior entre G e Ne de cerca de 0,66, mas Ne/N sem ganho (+0,03 e
   −0,08) e cobertura de G e Ne de 0,76 a 0,83 (excesso de confiança). Testes (`maf`, `nsf`,
   `mdn`, ensemble de 5 MAF, recalibração global como em `abc_calibrate()` com 500 simulações
   separadas, e 2.500 e 5.000 de treino), em 10 casos (quatro parâmetros da comunidade com 10
   mil; G, Ne/N e G/Ne nos dois ambientes), cobertura entre 0,85 e 0,95 com largura menor que a
   do RF: MAF 3 de 10; MAF recalibrado 8; NSF 8; ensemble recalibrado 8; MDN 7 (com R² de Ne/N
   menor); ensemble 6; com 2.500 ou 5.000 simulações tudo pior (R² de Ne/N 0,25 a 0,46). As
   falhas que restam ficam entre 0,825 e 0,845, a cerca de 3 EP de 0,9, no alcance da variação
   entre sementes (interpretação nossa). Leitura nossa: a NPE usa todas as simulações e dá
   intervalos mais estreitos com R² igual ou melhor, mas precisa de 10 mil simulações ou mais e
   de recalibração; não informa Ne melhor que o ABC-RF. Decidido em 2026-11-27: implementar
   `abc_npe()` depois do bloco K (i), com prioridade média, como wrapper fino do `neuralsbi` em
   Suggests (usa só `npe()`, `posterior()`, `sample()` e `prior_uniform()`, o que limita o risco
   de um pacote de quatro meses, um autor e versão 0.3). Mesma interface de `abc_fit()` e
   `predict()` sobre a tabela de `abc_table()`; NSF ou MAF; recalibração global com simulações
   separadas, ligada por padrão; aviso abaixo de cerca de 10 mil simulações; amostras do
   posterior conjunto para `plot()` e `abc_ppc()`; validação com várias sementes, para separar
   ruído das falhas entre 0,825 e 0,845; tags `srr` e testes no padrão rOpenSci.
2n. **Bloco K (i), partição eco-evolutiva no tempo, feito em 2026-11-27, critério atingido**
   (branch `block-k-eco-evo-partition`): nova `trait_change()`, com `summary()`, `print()` e
   `plot()` (ggplot2). Recebe uma simulação com `evolution` e `record_steps`
   (`simulate_metacommunity()` ou `simulate_evolving_metacommunity()`) ou um data frame de
   populações por passo (dados de campo, com coluna `genetic` opcional, de jardim comum). Nível
   da comunidade: a mudança da média ponderada entre passos consecutivos, por sítio, em
   sorting, turnover, mudança dentro das espécies e covariância, sem resíduo; entre as espécies
   presentes nos dois passos é a equação de Price (1970), com o sorting no termo de seleção e
   within + covariância no de transmissão. Dentro das espécies e na covariância, parte genética
   e parte plástica (o fenótipo é ḡ + b(E − E0); a parte plástica por passo sai de
   `environment_history`, não do `phenotype` pós-dispersão). Nível da população (`growth`, só
   simulações com um trait): a mudança do log da taxa de crescimento em evolução, plasticidade e
   ambiente (Ellner et al. 2011, eqns 5 e 6), com valores de Shapley sobre as seis ordens de
   mudança, extensão a três componentes da eqn 8 de Hairston et al. (2005, PDF conferido),
   variância fenotípica fixa em G + VE (suposição da média populacional). Validação
   (`data-raw/trait_change.R`, 20 réplicas de G ∈ {0, 1, 4} × b ∈ {0; 0,3; 0,6}, aquecimento ou
   ambiente estático, 36 sítios, 8 espécies): somas fecham com erro < 1e-8; partes genética e
   plástica nulas com G = 0 e b = 0; no aquecimento a parte genética cresce com G e a plástica
   com b em todas as combinações; no ambiente estático, parte plástica e efeito do ambiente
   nulos. Os valores de Shapley coincidem com a eqn 6 integrada na trajetória reta (gradiente no
   ponto médio, diferença 5e-14, porque o log do crescimento é quadrático). Padrões: com G = 4 a
   parte genética cai de 2,85 para 1,16 quando b vai de 0 a 0,6 (a plasticidade parece proteger
   da seleção; interpretação nossa); no crescimento, a evolução compensa boa parte do efeito
   direto do aquecimento (G = 1, b = 0: +0,16 contra −0,12), só nas populações que persistem.
   Price (1972) não foi necessário; Govaert et al. (2016) segue não verificado. Próximo:
   `abc_npe()` (ver 2m).
2o. **Bloco I (i), (ii) e (v), protótipo do motor multitrófico, feito em 2026-11-29, critério
   atingido** (branch `block-i-trophic`; o usuário trocou `abc_npe()` por este bloco, pensando
   nos artigos da Bocaina e das bactérias e nos dados de Livingston et al. 2017). Alvo de
   replicação escolhido em (i): Haegeman & Loreau (2014), modelo consumidor-recurso em duas
   manchas com dispersão diferente por nível. `data-raw/replication_haegeman2014.R` resolve a
   ODE (deSolve, só em `data-raw`) numa grade 61 × 51 de α × β nos quatro painéis da figura 2:
   os dez critérios fixados antes (quatro casos-limite e a exclusão dos especialistas no painel
   c) passaram, maior derivada no fim 9e-10, e as regiões batem com a figura (G aparece com
   α ≈ 4, S2 some com β entre 8 e 10). Nova `trophic_control()` (experimental), argumento
   `trophic` em `simulate_metacommunity()` e `mc_dynamics()`: espécies com presas na matriz
   `attack` são consumidores, com resposta funcional tipo II (`handling`, linear com 0),
   `efficiency` e `mortality`; ataque por sítio num array; basais seguem Beverton-Holt entre si;
   dispersão por nível pelo `dispersal` por espécie que já existia; `step_length` dá as taxas
   por unidade de tempo e `deterministic = TRUE` usa valores esperados (para comparar com
   EDOs). Sem consumidores, resultados idênticos aos de antes para a mesma semente (teste).
   Ainda não funciona com `evolution` nem com loteria. Validação em
   `data-raw/trophic_validation.R` (passo 0,05, 2000 unidades de tempo, grade 31 × 26): mesma
   composição que a ODE em 99,5%, 98,3%, 98,8% e 98,6% das células (critério ≥ 95%), diferença
   relativa mediana de biomassa de 2% a 4%; as 39 células discordantes ficam nas fronteiras
   entre regiões (provavelmente o passo e o horizonte fixo; não testado com passo menor).
   Lidos e não adotados como alvo: Moisset de Espanés et al. (2026, Scientific Reports,
   doi:10.1038/s41598-026-59353-6; código MATLAB sem licença, só leitura), candidato a teste
   qualitativo com muitas espécies; García-Callejas et al. (2019, Ecology,
   doi:10.1002/ecy.2820), só se houver forrageio entre manchas. Próximo: dados de Livingston et
   al. (2017) e replicação qualitativa; depois (vii), evolução de traits tróficos (Guariento et
   al. 2026).
2p. **Bloco I, dados de Livingston et al. (2017), feito em 2026-11-29: replicação empírica
   exata, replicação qualitativa no motor falhou** (branch `block-i-livingston`). Novo dataset
   `livingston2017` (Dryad doi:10.5061/dryad.79hb8, CC0; 3900 linhas, 3 réplicas × 3 distúrbios
   × semanas 2–6 × 100 manchas; seis presenças de ~5000 discordam do kcross_all.csv, mantidas).
   `data-raw/replication_livingston2017.R`: varpart de Hellinger com recurso, Didinium e MEMs
   largos (1–19) e finos (20–38), como no script suplementar; os 38 MEMs são os primeiros 38 dos
   44 positivos (rook com toro, como no original), sem teste por permutação, e geram os mesmos
   subespaços dos MEMs arquivados. As 16 frações das 30 paisagens com Didinium batem com as dos
   autores (diferença 0). Semanas 4–6: Didinium 28,9/13,5/7,4% (artigo 29/13/7), recurso
   4,4/8,8/5,6%, espaço 10,0/6,4/12,0%, total 39,7% contra 23,1% sem Didinium (artigo 39 e 22);
   C1–C3 passam nos dados (C3 por pouco). Critério combinado antes, (c) "omitir o predador passa
   o efeito ao espaço", contradiz o artigo e foi trocado por C3 antes de rodar. Simulação (grade
   10 × 10 sem toro, passo = dia, dispersão semanal, 50 réplicas por nível): rodada 1 calibrada
   nas ocupações da Fig. 2 (Didinium 0,35/0,15; Paramecium 0,37 com e 0,99 sem predador) falhou
   C1–C3 (recurso 25%, Didinium ~8% e plano); diagnósticos fora do varpart: Didinium agregado
   demais (I de Moran ~0,3 contra 0,00–0,15) e Colpidium ausente das manchas sem semente (0
   contra 0,23). Rodada 2, post hoc, com esses alvos e regra fixada antes (melhor conjunto,
   mais dois de sensibilidade): conjunto 1 falha C1–C3, conjunto 2 passa os três (mas recurso
   12–17%), conjunto 3 só C1. O efeito do predador depende da sua dispersão (exploratório:
   fração única 45% a 1% de 0,01 a 0,3 por semana) e não cai com o distúrbio, embora a ocupação
   caia. Hipótese não testada: falta o estágio de cisto (predador que persiste sem presas e não
   dispersa); no motor, mortalidade e dispersão não dependem das presas. Próximo: (vii),
   evolução de traits tróficos (Guariento et al. 2026), ou o cisto como item aberto do bloco I.
2q. **Bloco I, banco de dormência e cisto, feito em 2026-11-29: replicação parcial** (branch
   `block-i-dormancy`; pedido do usuário depois de 2p). Lidos Wisnoski, Leibold & Lennon (2019,
   AmNat 194: 135–151, doi:10.1086/704168; síntese sem modelo próprio, Box 3 com modelo de taxas
   constantes; cita Livingston et al. 2017 como "legado" críptico do predador dormente) e
   Wisnoski & Shoemaker (2022, Ecology Letters 25: 740–753, doi:10.1111/ele.13944, o modelo de
   Thompson et al. 2020 com banco de sementes); repositórios MCdorm e metacom-seedbank (GPL-3, só
   leitura). Nova `dormancy_control()` (experimental), argumento `dormancy`: germinação g e
   sobrevivência s binomiais por passo, só os ativos crescem, competem, são comidos e dispersam;
   `cue_half` para consumidores (g·F/(F+K), F = encontro com presas); `bank_disturbance`; saída
   `bank` e `bank_history`; g = 1 idêntico ao motor (teste). Ainda não funciona com `evolution`
   nem com loteria. `data-raw/replication_wisnoski2022.R` (grade reduzida: g 0,1/0,5/1, s
   0,5/0,99, 12 dispersões, 5 paisagens; critérios fixados antes): W1–W3 passam (sem banco, alfa
   unimodal e beta e gama em queda; com s 0,99 e g 0,1 em d > 10⁻², alfa 6× e gama 10× sem banco,
   artigo ~4× e ~10×); W4 falha (gama não cai com banco em d < 10⁻⁴: 29 contra 29); W5 mal
   especificado por mim (g 0,1 e s 0,5 não crescem nem no ótimo: g·r_max + (1−g)·s = 0,95).
   Post hoc: com g 0,2 a alfa desaba abaixo de d ≈ 2×10⁻⁴, o limiar do artigo, sem extinção
   total; o código deles usa sobrevivência s(1−g), não s como na eqn 4 (seguimos o artigo), e
   com essa convenção W3 passa e W4 falha. Cisto em Livingston (exploratório, mesmos alvos e
   regra da rodada 2 de 2p): conjuntos com cisto passam C1/C2/C3 = s/s/n, s/s/n, s/n/s (7 de 9,
   contra 4 de 9 sem cisto); a fração única do predador passa a cair com o distúrbio (18, 15,
   11%), mas sem ele o espaço ainda absorve sua variação (C3), e a agregação do predador não caiu
   (I de Moran 0,18–0,25). Previsão registrada confirmada só para C2. Aberto: por que nos dados a
   variação do predador vai aos resíduos e não ao espaço. Próximo: (vii), evolução de traits
   tróficos (Guariento et al. 2026).
2r. **Bloco I, mecanismo da falha em Livingston, feito em 2026-11-29: post hoc, sem valor de
   replicação** (branch `block-i-livingston-mechanism`; pedido do usuário depois de 2q).
   `liv_mechanism()` compara as transições semanais de presença do Didinium: observado,
   persistência 0,91, colonização com vizinho ocupado 0,064, de manchas isoladas 0,030, I de Moran
   0,08 (semanas 4–6); rodada 2, 0,86/0,26/0/0,30; com cisto, 0,84/0,10/0/0,21. O predador
   simulado avança em frentes e fica agregado, e os MEMs do modelo parcial absorvem sua variação
   (C3). Com dispersão semanal do predador de 0,01–0,02 (presas 0,1), C1–C3 passam com e sem
   cisto (conjuntos 1 e 2 da rodada 2; colonização com vizinho 0,03–0,07, I de Moran 0,07–0,14).
   Detecção imperfeita (`p_det`, opcional em `liv_simulate()`) não é necessária e com 0,7 quebra
   C1; com dispersão 0,1 e detecção 0,85 ou 0,7, C1 e C3 falham. Leitura não testada: o Didinium
   é raro em cada mancha e a transferência semanal raramente leva um indivíduo vivo (coerente
   com contagens locais não publicadas, fora do texto público). Fração explicada ainda maior no
   motor (61% contra 47% sem distúrbio). Artigo `replication-livingston` com GIF
   (`data-raw/animation_livingston2017.R`): presença do Didinium nas semanas 3–6, observado
   contra dispersão 0,1 e 0,02, e partição completa contra parcial.
2s. **Bloco I, item (vii), evolução de traits tróficos (Guariento et al. 2026), feito em
   2026-11-29: (a)–(c) validados** (branch `block-i-adaptive`). (a) `trophic_control(trait_attack
   = )` (experimental, feito por um agente Fable): ataque efetivo a_ij·c_i(x_i)·v_j(x_j), com o
   traço único de `evolution_control()` (média genética presa a `range`), seleção ΔX = G·dw/dx·dt
   a partir da taxa per capita trófica; consumidores não são selecionados pelo ambiente; recusa
   vários traços, `loci`, `immigrant_selection`, `variance_selection` e loteria.
   `data-raw/validation_guariento2026.R` (critério fixado antes, recurso com passo logístico
   exato r = exp(λK·dt)): 24 de 24 passam, x final 0,742/0,372/0,187/0,076 contra 0,739/0,370/
   0,1845/0,074 (K 5–50, α = 2, de x0 = 0,2 e 0,9) e x = 1 com α ≤ 1. (b) `adaptive_dynamics()`
   (experimental): PIP, gradiente de seleção e classificação das estratégias singulares (ES, CS:
   CSS, ramificação, Garden of Eden, repelente; Geritz et al. 1998), `plot()` em ggplot2. (c)
   `data-raw/validation_adaptive_dynamics.R`, fitness de invasão pelo motor: A2 (α ≤ 1, seleção
   para x = 1) passa; A1 (x* a menos de 0,01, CSS) falhou como pré-registrado (0,756/0,386/0,201/
   0,089), porque o passo de Beverton–Holt com r = 1 + λK·dt baixa o R de equilíbrio (2,81
   contra 3,24 em K = 10); post hoc, com o passo exato, passa (0,744/0,374/0,189/0,078). O piloto
   de clones tinha o mesmo viés. Abertos: fenótipo registrado com plasticidade pode sair de
   `range`; o `optimum` dos basais com `vulnerability` faz dois papéis; (d) extensão espacial ao
   longo do gradiente de K.
2t. **Bloco I, item (vii)(d), defesa ao longo de um gradiente de recurso, feito em 2026-11-29:
   D1 e D3 passam, D2 e D4 falham** (branch `block-i-spatial-defence`).
   `data-raw/spatial_guariento2026.R`: cadeia de 10 sítios com K de 5 a 50 (log), α = 2, recurso
   parado, presa com d_N e predador com d_P = d_N ou 0; versão de genética quantitativa
   (`trait_attack`) e de 25 clones fixos com chuva mínima. Critérios fixados antes: D1 (sem
   dispersão, x a 0,03 do x* local) passa, desvio 0,002; D2 falha por pouco (variância entre
   sítios cai de forma monotônica, 0,049 a 0,021 em d_N = 0,2, mas o desvio do x* cai de 0,0020
   a 0,0016 nas taxas baixas antes de subir a 0,069); D3 (um clone por sítio sem dispersão) passa;
   D4 falha (variância local só sobe na grade, 0,004 em 0,01 e 0,014–0,019 em 0,2; a regional não
   cai). Post hoc, até d_N = 2: variância local unimodal, pico em 0,2 (predador dispersa) ou 0,5
   (predador parado); a regional desaba (0,008 a 0,0003) só se o predador dispersa; com dispersão
   alta a cadeia toda fica tão defendida quanto os sítios produtivos (x ≈ 0,15), fluxo gênico
   assimétrico a partir dos sítios ricos (interpretação). Artigo `defence-gradient` com GIF
   (`data-raw/animation_spatial_guariento2026.R`).
2u. **Bloco I, item (vii)(d), teste D5, feito em 2026-11-29: D5a falha, D5b passa** (branch
   `block-i-defence-d5`). `data-raw/spatial_guariento2026_d5.R`: teste novo, com critérios
   fixados antes, da explicação da falha do D4 pelo déficit s do fenótipo vizinho (s ≈ 0,019 com
   10 sítios, 0,0042 com 20). Clones em cadeias de 10 e 20 sítios, grade de d_N de 0 a 2. D5a
   (pico da variância local cai por um fator de 2 a 8 com 20 sítios) falha no sentido oposto: o
   pico sobe de 0,2 para 0,5 (d_P = d_N) e de 0,75 para ≥ 2 (d_P = 0), razões 0,40 e 0,375. D5b
   (com 20 sítios, a regional cai abaixo da metade em d_N = 2 só se o predador dispersa) passa:
   0,0035 contra 0,0081 com d_P = d_N, 0,0087 com d_P = 0. A explicação por s sozinho está
   refutada; interpretação não testada: com mais sítios a mesma taxa por sítio move genes por um
   trecho menor do gradiente (variância local em d_N = 0,01 cai de 0,0036 para 0,0018). Artigo
   `defence-gradient` atualizado e passa a citar McPeek, Resetarits & Holt (2024, Phil. Trans.
   R. Soc. B, doi:10.1098/rstb.2023.0126) sobre distorções de abundância pela dispersão em teias.
2v. **Bloco I fechado em 2026-11-29** (branch `block-i-close`). (vi) `trophic_levels()` (nível
   pela cadeia mais curta até uma basal; `NA` para consumidores sem caminho até uma basal) e
   `trophic_stats()` (estatísticas de comunidade e temporais de `summary_stats()` por nível,
   mais `species` e `persisting`), as duas experimentais; `summary_stats()` não mudou, para
   não alterar os nomes usados no ABC; os testes conferem que cada nível dá o mesmo que
   `summary_stats()` só com suas espécies. (iii) já estava coberto: `dispersal`, `extirpation`
   e `kernel_group` aceitam valores por espécie; agora documentado em `trophic_control()` e
   testado junto com `trophic`. (iv) ajudas de `trophic_control()` e `food_web_dynamics()`
   explicam a relação (modelos separados: um sítio, tempo contínuo e coevolução contra teias no
   espaço em passos discretos); `food_web_rates()` é análise de taxas em árvores e fica com o
   item (iv) do Bloco D. Ficam abertos, fora do fechamento: os dois itens de depois do D5 e a
   interface geral de teias que a ajuda de `trophic_control()` anuncia.
2w. **Bloco K, item (ii), gradiente de urbanização, feito em 2026-11-29: U1, U3 e U4 passam, U2
   falha no sentido oposto** (PR #192, mesclado em 2026-11-29). `data-raw/urban_gradient.R`: as 40 poças
   de `anurans` (kernel exponencial de 3 km, cidades isoladas), cobertura urbana como ambiente,
   44 espécies com ótimo realizado (média da cobertura urbana ponderada pelas contagens), G = 10,
   urbanização em rampa (`env_time`, de metade da cobertura observada até ela) com ruído de
   desvio 10; fatorial conectividade (`dispersal_site`, 1 − 0,8u/100) × variância (ruído vezes o
   mesmo fator), 100 réplicas, mais 10 locos para o U4. Critérios na diferença de inclinações
   contra a cobertura urbana: U1 (variação de traits, menor variância) −12% da inclinação, passa;
   U2 (carga, menor conectividade) −14%, falha, a carga das poças urbanas cai de 0,32 para 0,29,
   carga de migração (interpretação); U3 (extirpação) +14%, passa, 0,37 para 0,41; U4
   (variância genética com locos) −7%, passa. U1 e U4 só passam em termos relativos: variação de
   traits e variância genética sobem com a cobertura urbana em todas as células (26 contra 310;
   22 contra 56), sem homogeneização em termos absolutos. Artigo `urban-gradient` com GIF
   (`data-raw/animation_urban_gradient.R`).
2x. **Bloco K, item (iv), recuperação dos gradientes de seleção, feito em 2026-11-29: L1, L2 e L3
   passam; Bloco K fechado** (PR #194, mesclado em 2026-11-29). `data-raw/selection_gradients.R`:
   20 simulações (grade 6 × 6, oito espécies, σ = 15, G = 4, V_E = 1, aquecimento de 0,1 por
   passo), indivíduos de `sample_individuals(source = "evolution")` com n de 25 a 400 e prole
   Poisson com média igual à taxa de crescimento do nicho gaussiano; β e γ de Lande & Arnold
   (1983, Evolution 37: 1210–1226, doi:10.1111/j.1558-5646.1983.tb00236.x, conferido no
   Crossref) contra os valores analíticos. Os três critérios passam já com n = 25 (erro médio de
   β < 0,001, de γ < 0,004; cobertura de 94,6% a 96,5%). Post hoc: poder para β ≠ 0 de 10% (n =
   25) a 56% (n = 400), e para |β| > 0,1 de 18% a 98% (84% com n = 200); γ (≈ −0,02, nicho
   largo) detectado em 5% a 7% com qualquer n, a taxa de falsos positivos. Feito sem o item (i)
   do Bloco D: a aptidão vem do nicho do modelo aplicado aos indivíduos amostrados. Artigo
   `selection-gradients` com GIF (`data-raw/animation_selection_gradients.R`). O item (iii) foi
   fechado como coberto: a análise intra e interespecífica já existe (`trait_flex()`,
   `trait_gradient()`, `nested_variance()`), e traits de indivíduos que afetam a dinâmica ficam
   no Bloco L (IBM).
2y. **Desenho de campo para gradientes de seleção, feito em 2026-11-29: D1, D2 e D3 passam**
   (PR #195, mesclado em 2026-11-29). `data-raw/selection_design.R`: uma espécie em grade 10 × 10, com
   aquecimento mais rápido ao longo de um gradiente (0,15g + ruído por sítio), inclinação de β
   no gradiente ≈ 0,13; orçamento de 2000 indivíduos em 80 × 25, 40 × 50, 20 × 100, 10 × 200 e
   5 × 400; estimativa em duas etapas. Poder de 93%, 86%, 82%, 60% e 32%; viés < 0,006,
   cobertura de 0,950 a 0,958. Para a pergunta de como β muda ao longo do gradiente, muitas
   populações com poucos indivíduos rendem mais; com custo fixo por população, o ótimo vai para
   menos populações (não modelado). Seção nova no artigo `selection-gradients`.
2z. **`wright()` e `kernel_sigma()`, e estudo do wright, feitos em 2026-11-29** (PR #196,
   mesclado em 2026-11-30; pedido da sessão do Cap 1, ECY25-0086). Wright de Richardson et al. (2014,
   TREE 29: 165-176, doi:10.1016/j.tree.2014.01.002, conferido no Crossref e no PDF, Box 2);
   d = D / (σ√k), com raio da vizinhança 2σ para k = 4, é leitura nossa do Box 2.
   `data-raw/wright_identifiability.R` (4 processos x escala e forma do kernel x paisagem, 100
   réplicas, σ exato): W1 passa (nenhum par microgeográfico no nulo); W2 falha em parte (kernel
   gaussiano de escala 1: 11-12% de pares microgeográficos sob seleção); W3 e W4 falham porque
   o w fenotípico separa os processos em sentido que muda com o kernel (seleção fica em 0,8-1,0;
   deriva e plasticidade sobem de 0,6-0,9 a 1,3-1,4); o w genético separa seleção e plasticidade
   (AUC 1) e w com a associação ambiental separa deriva e seleção (AUC 0,97-1). Post hoc: a
   associação ambiental separa plasticidade e seleção (AUC 0,84-1). `data-raw/wright_gene_flow.R`
   (teste novo, critérios fixados antes): H2 e H3 passam, H1 falha só no primeiro passo com
   seleção fraca (7 de 18) e H4 falha no sentido oposto; o fluxo gênico desfaz o ajuste da
   adaptação local ao ambiente (inclinação de 0,72-0,99 a 0,02-0,06), e a plasticidade mantém a
   associação em 0,90-0,92. Artigo `wright` com GIF (`data-raw/animation_wright.R`). Abertos: a
   variante contínua (inclinação por distância) e o porquê do H4.
2za. **Calibração das taxas do Bloco K com o PROCEED v6.2, feita em 2026-11-29** (PR
   #197). PROCEED v6.2 (Gotanda & Gorné 2022, Borealis
   doi:10.5683/SP3/NXSL3Q, CC0; Gorné et al. 2025, Ecology 106: e70009, conferidos no DataCite
   e no Crossref), baixado pelo `data-raw/proceed_calibration.R` sem entrar no pacote: mediana de
   0,0036 haldanes com 100 a 1000 gerações. As simulações eram rápidas demais (rampa urbana 0,020
   haldanes, percentil 95; aquecimento dos gradientes de seleção 0,045, acima do percentil 99),
   embora o β simulado (mediana 0,06) bata com Morrissey (2016, JEB 29: 1882-1904,
   doi:10.1111/jeb.12950, |β| médio 0,090). Rodadas de sensibilidade com critérios fixados antes
   (686bbe91): urbanização com rampa de 500 passos (0,0059 haldanes, C0 passa; U1, U3 e U4
   passam e U2 falha no mesmo sentido); gradientes de seleção com 0,0085 por passo (L1-L3 e C1
   passam, |β| mediano 0,027); desenho de campo com taxas reduzidas (D3 e C2 passam, D1 e D2
   falham: poder de 6% a 8% em todos os desenhos). Leitura: com β = haldanes / h², a mediana do
   PROCEED e o β de Morrissey pedem h² ≈ 0,04 se a seleção mantém a direção (interpretação,
   ligada ao paradoxo da estase, sem referência conferida). Seções novas nos artigos
   `urban-gradient` e `selection-gradients`.
2zb. **Bloco L, item (i): protótipo do motor individual, feito em 2026-11-30.** Critérios
   L-a a L-c fixados antes de rodar (249cae1d). `data-raw/ibm_prototype.R`: o caso de Leibold
   et al. (2019) com indivíduos (grade 10 × 10, 40.000 indivíduos, loteria de 400 microsítios,
   fecundidade de Poisson pelo nicho, herança clonal ou sexual com segregação G/2), em R puro
   e vetorizado. L-a passa: 0,0084 s por geração (clonal) e 0,0114 s (sexual), com 90 a 120
   vezes de folga sobre o limite de 1 s. L-b passa: saída na classe `mc_sim`, e
   `summary_stats()`, `persistence()` e `maladaptation()` rodam sem mudança. L-c: o IBMPopSim
   (`data-raw/ibm_prototype_ibmpopsim.R`, tradução em tempo contínuo) levou 0,072 s por geração
   e precisa de compilador, então o motor fica em R puro. O `individual` (mrc-ide) saiu do CRAN
   em 2022 e ficou de fora. Escolha do modo sexual a conferir: pai sorteado na mancha e espécie
   da mãe com peso pela aptidão. Próximo: levar o motor para `R/` como `simulate_individuals()`
   e validar com critérios fixados antes (item iii), no limite de muitos microsítios contra o
   motor de populações com loteria e depois contra Urban & De Meester (2009) e Leibold et al.
   (2019). O SLiM (GPL-3) pode servir de referência externa em `data-raw`, nunca no pacote.
2zc. **Bloco L, item (iii): validação do protótipo, feita em 2026-11-30: V1 e V2 passam, H-L1
   só com G = 20, H-L2 não se sustenta.** Critérios fixados antes (1e4dab7a),
   `data-raw/ibm_validation.R`. V1: sem evolução, o motor individual reproduz o de populações
   com loteria (proporção da sp1, manchas compartilhadas e abundância por mancha dentro de 2
   erros-padrão, KS p de 0,34 a 0,57). V2: com 4000 microsítios, a resposta à seleção segue
   Lande com a variância realizada (diferença máxima de 0,37% da mudança total). V3 (Leibold et
   al. 2019, Nm = 10): com G = 20, 9,4% de manchas compartilhadas no motor individual e 9,0% no
   de populações; com G = 200, 52,5% no individual, e o de populações perdeu uma espécie nas 10
   réplicas (o individual manteve as duas em 6). Leitura: remover imigrantes mal adaptados um a
   um não traz a dominância local deles no modelo infinitesimal, mas o motor individual evita a
   perda rápida de espécies atribuída à deriva das médias (interpretação). Próximo: locos com
   mutação a partir de variância zero no motor individual, o candidato que resta para a
   dominância local; gerações sobrepostas para Urban & De Meester (2009); depois
   `simulate_individuals()` em `R/`.
2zd. **Bloco L: locos com mutação no motor individual, feito em 2026-11-30: sem dominância
   local.** Hipóteses fixadas antes (7e13ad91), `data-raw/ibm_loci.R`; `loci` novo em
   `simulate_individuals_proto()` (10 locos diploides, efeito 5, recombinação livre, sem variância
   inicial), sem mudar os casos sem locos (`identical()`). Com Nm = 10 e μ de 1e-4, 1e-3 e 1e-2
   (10 réplicas, 5000 gerações), o motor individual e o de populações com locos deram quase as
   mesmas classes: 94,0% e 94,7% de manchas pré-adaptadas com 1e-4 (G ≈ 2 no fim), 86,7% e
   89,7% com 1e-3, quase tudo compartilhado com 1e-2. H-M1 só com 1e-4 (6,0% compartilhadas),
   H-M2 e H-M3 não se sustentam (manchas trocadas de 0% a 0,3%). Leitura: as explicações
   individuais do roadmap (imigrantes removidos um a um, menos variância em populações
   pequenas, locos em indivíduos) não trazem a dominância local de Leibold et al. (2019)
   (interpretação). Restam sem teste: seleção na sobrevivência (viabilidade) em vez da
   fecundidade, gerações sobrepostas e variação ambiental entre microsítios. Custo com locos:
   0,024 s por geração.
2ze. **Bloco L: seleção na sobrevivência com gerações sobrepostas, feita em 2026-11-30: sem
   dominância local.** Hipóteses fixadas antes (bbc811b9), `data-raw/ibm_survival.R`, motor
   `simulate_individuals_survival()` (sobrevivência (1 − d) f a cada passo, d = 0,1, ω = 20,
   fecundidade Poisson(1) sem relação com o traço, loteria só nas vagas, locos de Leibold et al.
   2019). Com μ = 1e-4 e Nm = 10, 99,0% de manchas pré-adaptadas, 1,0% compartilhadas e nenhuma
   trocada: H-S1 passa, H-S2 e H-S3 não. Seleção por espécie em todos os cenários (98,3% a
   99,0%, compartilhadas abaixo de 2% mesmo com Nm = 100), com G de 0,28 a 0,36 no fim (contra
   1,99 com seleção na fecundidade). Motor por contagens conferido contra a versão indivíduo a
   indivíduo num sistema reduzido (não commitado). Leitura: a seleção na sobrevivência remove
   variância e imigrantes mal adaptados mais depressa e leva à seleção por espécie, não à
   neutralidade regional (interpretação). Como todos os motores e mecanismos convergem, o
   próximo passo é reler o SI de Leibold et al. (2019) e conferir a tradução (parâmetros da
   Tabela S2 como citados no artigo de replicação) antes de testar outro mecanismo.
2zf. **Bloco L: a tradução da dispersão de Leibold et al. (2019) estava errada; com a demografia
   deles, o motor individual dá a dominância local (2026-11-30).** O SI e o código Java do modelo
   (Zenodo doi:10.5281/zenodo.2280982, GPL-3, só lido) mostram natalidade logística por indivíduo,
   b·Nⱼ(1 − Nⱼ/K) com b = 2, 600 microsítios, K = 400, σe = 0,02 e distâncias em toro. O "Nm =
   10" deles é b·K·m/d e supõe contribuição 1 por adulto; perto do equilíbrio, cada mancha recebe
   cerca de 0,5 imigrante por geração, e nós usávamos 10. Hipóteses fixadas antes (55a7b667),
   `data-raw/ibm_demography.R`: com m = 1,25e-3, na geração 5000, 50,5% de manchas pré-adaptadas,
   43,2% trocadas e 6,3% compartilhadas (9 de 10 réplicas com as duas espécies), H-D1 e H-D2
   passam; 0,58 imigrante por mancha por geração. Com m = 1,25e-2 (5,8 imigrantes) volta a
   seleção por espécie (97,9%); com 1,25e-4, metade das manchas trocadas, mas com perda de
   espécies. Leitura: a dominância local vem da dispersão realizada baixa, não de um mecanismo
   ausente (interpretação; a rodada mudou várias coisas juntas). Consequências: a conclusão do
   artigo `replication-leibold` ("remains unexplained") e as do Bloco H precisam ser revistas.
   Próximos: isolar o papel da dispersão (motor de populações com cerca de 0,5 imigrante por
   geração), depois revisar o artigo de replicação.
2zg. **Leibold: o motor de populações com a dispersão realizada (2026-12-01).** Hipóteses
   fixadas antes (85df781c), `data-raw/leibold_realised_dispersal.R`: G constante, Nm 0,25, 0,5
   e 1, imigração Poisson e multinomial, 50 réplicas de 10.000 gerações. Com Nm = 0,5 e G de 100
   a 400: 45,5–47,2% de manchas trocadas e 5,3–7,0% compartilhadas (H-P1 passa), R² de tipo de
   mancha ≤ 0,001 para composição e 0,86–0,91 para o ótimo médio (H-P3 passa). As duas espécies
   persistiram até a geração 10.000 em só 9 a 19 de 50 réplicas (H-P2 falha; o protótipo IBM
   manteve 9 de 10). Leitura: a dominância local vinha da tradução da dispersão; a deriva
   regional mais rápida não vem dela, e parece vir de como o motor representa G e a deriva
   (populações menores com G constante alto, 228–316 contra 360 sem evolução; não testado).
2zh. **Bloco L, itens (i), (ii) e (iv): o motor individual foi para `R/` como
   `simulate_individuals()`, feito em 2026-11-30.** Um motor com opções
   (`R/simulate_individuals.R`), em R puro e vetorizado: `individual_control()` escolhe a
   seleção (`"survival"`, o padrão, com a demografia de Leibold et al. 2019: sobrevivência
   (1 − d)·f a cada passo, natalidade logística b·Nⱼ(1 − Nⱼ/K) distribuída pela matriz de
   dispersão, microsítios com variação ambiental, mãe uniforme na mancha de origem e pai
   uniforme na espécie dela; ou `"fecundity"`, a loteria com gerações discretas do primeiro
   protótipo), a herança (sexual ou clonal) e a demografia (`microsites`, `capacity`, `birth`,
   `mortality`, `microsite_sd`, `snapshots`). A genética vem de `evolution_control()`: modelo
   infinitesimal (`genetic_var`, `env_var`, `mutation_var`, novo aqui) ou `loci` diploides com
   mutação; `ne_ratio`, `plasticity`, `steps_per_generation`, `founder`, `immigrant_selection`
   e `variance_selection` fora do padrão dão erro. A largura da seleção é o `sigma` de
   `traits` nos dois modos (o ω de Leibold et al.), ou o `omega` de `individual_control()`, pedido
   pelo usuário, que então substitui o `sigma` nos `traits` da saída; o ruído do fenótipo é o `env_var`. A
   dispersão em toro deles se escreve com `landscape_grid(torus = TRUE)` e `dispersal = m`
   (núcleo simétrico, então a normalização por origem do pacote e a por destino deles
   coincidem; diferença máxima de 2e-19 na matriz), sem mexer em `R/landscape.R`. Saída
   `mc_sim` com `evolution` (médias, variâncias e frequências alélicas), `demography` (somas
   entre registros: adultos, recrutas, imigrantes, extinções) e retratos opcionais;
   `summary_stats()`, `persistence()`, `maladaptation()`, `trait_change()` e
   `sample_individuals()` rodam sem mudança (o `trait_change()` parava com variância por
   população, `mutation_var` ou `loci`, também no motor de populações: corrigido). Equivalência
   com os protótipos, mesma semente: saída idêntica (`identical()`) ao
   `simulate_individuals_leibold()` em 3000 passos (abundâncias, médias, variâncias, fluxos e
   frequências alélicas) e ao `simulate_individuals_proto()` em 500 gerações nos modos clonal,
   sexual e com locos (com os retratos). Custo com 100 manchas: 0,0041 s por passo no modo de
   sobrevivência (600 microsítios; 0,041 s por geração de 10 passos, igual ao protótipo) e
   0,0089, 0,0120 e 0,0254 s por geração na loteria clonal, sexual e com locos (400
   microsítios). Não portado: o motor intermediário de `data-raw/ibm_survival.R`
   (sobrevivência com loteria de Poisson), que não deu dominância local. Testes em
   `tests/testthat/test-simulate_individuals.R` (equilíbrio logístico, equação do criador,
   V1 barato contra o motor de populações). Próximos: item (iii) com o motor de `R/` contra
   Urban & De Meester (2009), item (v) (gradientes de Lande & Arnold com aptidão individual)
   e o artigo com a demografia de Leibold et al. (2019). Opções novas para o modelo individual de
   Urban & De Meester (2009), em 2026-11-30: `dispersal` por espécie, `pool_from` (o sítio
   fechado não é destino e a prole fica na mancha da mãe), `capacity = Inf` (natalidade
   constante), `loci` com herança clonal (cópia do genótipo da mãe com mutação por gene; n
   locos diploides = 2n haploides) e `loci$frequency` (variação permanente nos fundadores,
   também aceita pelo motor de populações como frequências do pool); o caso deles está em
   `data-raw/ibm_urban.R` (`run_urban_ibm()`), sem estudo rodado. `loci$mutation` também
   aceita um valor por espécie, nos dois motores: com mutação 0 e fundadores fixos a espécie 2
   não evolui (cenários `mutation_sp1` e `standing_sp1`).
2zi. **Bloco I, teste preditivo de Livingston et al. (2017), feito em 2026-12-01: nenhum
   mecanismo apoiado** (`data-raw/livingston_predictive.R`; critérios P0–P5 fixados antes,
   72918af5, com emenda declarada f038c849 e detalhes de cada etapa fixados antes de rodar).
   Calibração só em estatísticas fora da partição, nas paisagens sem distúrbio; partição e
   paisagens perturbadas previstas sem reajuste. Etapa 1: M1 emigração baixa do predador
   (referência, não cega), M2 raridade (dispersão igual à das presas), M3 falha de
   estabelecimento. Nenhum passou: P1 falhava pelo Colpidium sem semente, preso aos parâmetros
   fixos das presas (falha do desenho). Emenda: presas calibradas em dois passos; o Colpidium
   passou a 0,26–0,29, e P1 passou a falhar pelo predador (quem coloniza pouco também ocupa
   pouco). M2 rejeitada (colonização de vizinhos ≥ 0,25). Etapa 2 sobre o M3: contaminação
   (ε = 0,1 levou a colonização isolada a 0,011) e detecção dependente da densidade; etapa 4a,
   emigração do predador que cai com a presa (inclinação de origem negativa, como nos dados);
   etapa 4b, interferência de Beddington–DeAngelis (novo `interference` em `trophic_control()`,
   aprovado pelo usuário). Nenhum apoiado. A falha comum a todos: a fração única do Didinium
   não cai com o distúrbio (0,30–0,40 em todos os níveis; observado 0,29 → 0,07), o predador
   simulado persiste menos sob distúrbio e a inclinação na mancha receptora fica positiva
   (observado −0,17). Os métodos do artigo mostram três coisas fora do modelo: a placa nova
   traz recurso fresco (algas ou semente), 10% do meio renovado por semana, e as contagens do
   Didinium incluem cistos (o cisto exploratório de 2q já reproduzia a queda do efeito do
   predador com o distúrbio). Próximo possível: teste com recurso reposto pelo distúrbio e
   cistos na contagem, com critérios novos.
2zj. **Bloco L, item (iii): Urban & De Meester (2009) no motor individual, feito em
   2026-12-01.** Critérios fixados antes de rodar (971a203d) em `data-raw/ibm_urban_study.R`;
   figuras em `data-raw/figures_ibm_urban.R`; seção nova no artigo `replication-urban`. A
   imigração realizada bate com a deles (26,0 por fonte e geração contra 25,6; 232 no sítio
   novo nos 10 primeiros passos contra ~250). Cinco de sete hipóteses suportadas: H-U1 (0,972),
   H-U3 (0,778), H-U4 (+0,031), H-U5 (0,39) e H-U6 (−0,33). H-U2 falha por pouco (0,747 e
   +0,141 sobre o `none`, contra 0,75 e 0,15) e H-U7 falha (perda da própria fonte em 60%, 45%
   e 48% das réplicas a m = 0,01, 0,05 e 0,10). Com 20 passos ou mais de vantagem, o primeiro a
   chegar fica com 87–98% do sítio novo (51–61% sem evolução): o efeito de ordem que o motor de
   populações não deu. Leitura post hoc: as fontes se misturam perto de 50:50 até o passo 2000
   em todas as taxas, o que parece deriva ecológica entre espécies equivalentes, não fluxo
   gênico do sítio novo. Próximos do Bloco L: item (v) (gradientes de Lande & Arnold com
   aptidão individual) e o artigo com a demografia de Leibold et al. (2019).
2zk. **Bloco I, teste de Livingston et al. (2017) com recurso reposto e cistos, feito em
   2026-12-01: nenhum mecanismo apoiado** (`data-raw/livingston_disturbance.R`; critérios
   D1–D3 fixados antes, 1c1233f6). Todos os modelos incluem a renovação semanal de 10% do meio;
   o distúrbio remove indivíduos ativos e cistos. Modelos: B (só a renovação), R (crescimento
   das presas maior em placas novas), K (cistos do Didinium, presença contada com cistos) e RK.
   Calibração em dois passos nas paisagens sem distúrbio. Nenhum modelo passa D1, D2 ou D3.
   Com a renovação, a fração única do Didinium agora cai com o distúrbio em todos os modelos,
   inclusive B (B 0,48, 0,43, 0,34; K 0,47, 0,44, 0,32; observado 0,289, 0,135, 0,074), mas
   começa alta demais e cai 25–30% contra 75%. O predador persiste menos sob distúrbio (0,82 e
   0,66 contra 0,904 e 0,759), e a fração do recurso fica em 0,005–0,02 (observado
   0,044–0,088). Os cistos reduzem à metade a colonização de vizinhos e não elevam a
   persistência. Leitura: a falha parece estar na força do predador nas paisagens sem
   distúrbio, não na resposta ao distúrbio.
2zl. **Bloco L, item (v): gradientes de Lande & Arnold com a aptidão realizada, feito em
   2026-12-01.** Os retratos de `simulate_individuals()` ganham `id`, `microsite_env` e a
   aptidão realizada no passo seguinte (`survived`/`offspring` na sobrevivência,
   `offspring`/`recruits` na fecundidade), sem consumir sorteios. Critérios fixados antes de
   rodar (819031bc) em `data-raw/ibm_selection_gradients.R`; figura em
   `data-raw/figures_ibm_selection_gradients.R`; seção nova no artigo `selection-gradients`.
   G1 a G5 suportadas desde n = 25: erro médio de β ≤ 0,0013 (sobrevivência, |β| médio 0,051)
   e ≤ 0,0022 (fecundidade, 0,110); cobertura 0,91–0,93 e 0,95–0,96; β analítico do Bloco K
   com r = 0,997 e 0,99997. Post hoc: poder para |β| > 0,1 com n = 200 de 53% na
   sobrevivência e 91% na fecundidade; γ analítico 12% mais negativo que o condicional na
   sobrevivência (covariância fenótipo × microsítio, não testada). Mapa de aninhamento
   atualizado: os modelos individuais ficam sem lacunas. Próximo do Bloco L: o artigo com a
   demografia de Leibold et al. (2019).
2zm. **Bloco I, teste de escala das contagens e da dispersão de Livingston et al. (2017), feito
   em 2026-12-01: hipótese rejeitada, réplica fechada como parcial**
   (`data-raw/livingston_scale.R`; critérios P1s e D1–D3 fixados antes, cc7711b9; T0 com as
   mesmas sementes nos dois modelos, correção declarada antes da calibração, 1bb44ccf). Uma
   auditoria (Fable) confirmou a partição (6e-15 contra o arquivo dos autores) e achou a
   diferença de escala: a contagem é uma amostra de 100 µL de uma placa de 12 mL, e a
   dispersão do protocolo é cerca de 0,001 por semana. Modelo S: indivíduos por placa,
   amostra Binomial(N, 1/120), qualidade lognormal das placas, dispersão fixa em 0,001,
   presença do Didinium na amostra ou na placa. Nenhuma variante passa P1s, D1, D2 ou D3. A
   fração única do Didinium agora cai 75–80% com o distúrbio, como observado, e a do recurso
   chega à ordem observada (0,060 sem distúrbio), mas a do Didinium fica baixa demais (0,124,
   0,067, 0,029) e a do espaço alta demais (0,22–0,31 contra 0,06–0,12); a Paramecium sem
   Didinium ocupa 0,80–0,84 (observado 0,992), e placas esvaziadas ficam vazias por semanas.
   Pela regra registrada, a réplica fecha como parcial; seção nova "Predictive tests" no
   artigo `replication-livingston`. Leitura não testada: as presas recolonizam mais rápido do
   que 3 µL permitem, enquanto o predador se move pouco.
2zn. **Bloco L: Leibold et al. (2019) no motor individual, feito em 2026-12-01.** Critérios
   H-L1 a H-L5 fixados antes de rodar (7304b77f) em `data-raw/ibm_leibold_study.R`; 30
   réplicas de 10.000 gerações, controle sem evolução e varreduras de Nm (1, 3, 30, 100) e da
   extinção (0, 0,001, 0,05); figuras em `data-raw/figures_ibm_leibold.R`; seção nova "The
   individual-based engine" no artigo `replication-leibold`, com introdução e Summary
   atualizados. As cinco hipóteses suportadas no cenário principal: 6,0% de manchas
   compartilhadas (H-L1), 44,0% trocadas (H-L2), R² do tipo de mancha 0,023 na composição e
   0,943 no valor genético médio (H-L3), duas espécies até a geração 10.000 em 28 de 30
   rodadas (H-L4), e sem evolução a pré-adaptada fica com 97,6% (H-L5). Varreduras: Nm = 30
   dá 12% compartilhadas e Nm = 100 volta à separação de espécies (98,7%); Nm = 1 e 3 dão
   monopolização quase total, mas perdem uma espécie em 26 e 18 de 30 rodadas; sem extinção
   não há troca, e com 0,05 uma espécie some em todas as rodadas (mediana na geração 1250).
   O motor individual mantém as duas espécies onde o motor de populações com G constante
   perdia uma (18–38% de persistência); a causa no motor de populações segue sem teste.
2zo. **Bloco I, item (a) após o D5, escala espacial da dispersão, feito em 2026-12-01:
   interpretação rejeitada** (`data-raw/spatial_guariento2026_scale.R`; critérios T0, S1 e S2
   fixados antes, bd643dad). Clones em cadeias de 10, 20 e 40 sítios (a de 40 nunca rodada
   antes), d_N em grade log10 de passo 0,1, d_P = d_N ou 0; dispersão reescalada como
   d·(Δ/Δ₁₀)^p, com p = 1 (linear) ou 2 (difusiva). T0 passa. S2 (meia queda da variância
   regional) passa só com p = 2: 0,41, 1,66 e 6,96, expoentes 1,87 a 1,99. S1 (pico da variância
   local) falha nas duas: com p = 2, só o par 10–20 sai da tolerância (1,70 e 1,60 contra 1,5);
   expoentes dos picos de 1,29 a 2,63. A altura do pico cai com o número de sítios quando o
   predador dispersa (0,0143, 0,0110, 0,0089), e com d_P = 0 o pico é um platô largo. Leitura
   não testada: a variância regional segue a escala difusiva, e a local depende também da
   diferença de fenótipo entre vizinhos. Parágrafo novo no artigo `defence-gradient`.
2zp. **Bloco I, item (b), seleção de habitat e evolução da propensão a dispersar, feito em
   2026-12-02, PR #217** (McPeek, Resetarits & Holt 2024; `data-raw/validation_mcpeek2024.R`; critérios
   V1 e V2 fixados antes, V2 commitado antes de rodar). Motor: `trophic_control(basal =
   "ricker")`, `mortality` por sítio, `dispersal_rule = "habitat_selection"` e
   `disperser_survival` em `simulate_metacommunity()`/`mc_dynamics()` (só modo determinístico),
   e `dispersal_lineages()`. O modelo saiu do código Java dos autores (figshare, CC BY 4.0; o
   texto completo não foi acessível). V1 passa nos 30 casos (diferença relativa máxima 6e-14;
   medida trocada para absoluta nas células nulas antes da rodada completa). Com partida igual
   em todas as manchas, a seleção de habitat directed depende do arredondamento (V1b,
   informativo). V2a passa (max |D| passivo 1,28 a 1,57); V2b falha no sentido oposto (|D| médio
   menor com seleção de habitat nos 4 cenários: 0,02 contra 0,87 com sobrevivência 1; 0,42
   contra 0,79 com 0,9); V2c falha (propensão cai a ~0 com passiva; 0,04 e 0,05 nos consumidores
   com seleção de habitat). O PDF, lido depois da rodada, mostra que o desenho deles é outro: 16
   manchas de mesma média, directed sem custo, um parâmetro (c, f ou x) com ruído no espaço e no
   tempo (DP 0,5, 0,1, 0,025), 50000 gerações, 100 réplicas; distorção = abundância com
   variação / sem variação (Tabela 2). Logo V2 não testa o artigo. Aberto: réplica do desenho
   deles (Tabelas 1 e 2, Figs. 2 a 4), critérios fixados antes; exige mortalidade variando por
   sítio e passo. Artigo `replication-mcpeek`.
2zq. **Bloco I, item (b), réplica do desenho de McPeek et al. (2024), feita em 2026-12-02, PR #218 (afd362c9)**
   (`data-raw/replication_mcpeek2024.R`; critérios R0 a R3 commitados antes de qualquer rodada,
   a3ec40ec). Motor: `mortality` de `trophic_control()` aceita função do passo. Desenho do
   artigo: 16 manchas de mesma média, directed sem custo, 21 linhagens, um parâmetro com ruído
   por mancha e geração (c, f ou x), 13 combinações de módulo e fonte × 2 estratégias, 100
   réplicas de 50000 gerações (4,7 h em 8 núcleos). R0 passa (diferença relativa máxima
   8,4e-14). R1 passa: 31/37 com passiva (6 células "no selection" com média longe de 0,5),
   39/39 com seleção de habitat. R2 passa nas duas: R2a 35/36 e 36/36, R2b 36/36 (maior
   diferença 0,016), R2c 3/3. R3 passa: |razão − 1| médio 0,308 contra 0,102 (artigo 0,308 e
   0,104), 30 contra 16 células fora de [0,98; 1,02] (artigo 30 e 17). Sem critério: a maioria
   dos polimorfismos da Tabela 1 aparece; o de P em P-N2-R com ruído em c não. Seção nova no
   artigo `replication-mcpeek`.
2zr. **Motor individual: ambiente no tempo, plasticidade, vários traits e loci pleiotrópicos,
   feito em 2026-12-03, PR #219 (744ba378)** (pedido da sessão do Cap 1 do Marcos, sem os dados dele;
   `data-raw/validation_individuals_mv.R`; critérios V0 a V8 commitados antes de rodar V3 a
   V8). `simulate_individuals()` ganha `env` e `env_time`; `individual_control(plasticity =
   "developmental" | "labile")`, com `plasticity` de `evolution_control()`; `traits` em lista
   por eixo com G e E matriciais; `loci$effect` matricial (G erode com a deriva). V0 a V2
   exatos (padrões idênticos bit a bit a afd362c9). V3 0,009; V4 0,493 contra 0,5; V5 forma
   0,011 e tr(B) −1,5%; V6 −6,3% (N = 10, previsto pelo sorteio dos fundadores) e −1,5% (N =
   25); V7 passa, mas o motor individual fica ~6% acima do populacional nos dois eixos (EP
   0,6%); V8 passa. Desvio de V7 explicado post hoc
   (`data-raw/validation_individuals_v7_posthoc.R`): some sem migração, e uma recursão de duas
   classes (residentes e imigrantes, cada uma selecionada antes de a recombinação as juntar)
   o reproduz a ~1 ponto; o ponto restante bate com a covariância realizada acima de G. Com
   herança clonal o excesso vai a 34%. Artigo `validation-individuals`.
2zs. **Motor individual: convergência da erosão de G com o número de loci, feito em
   2026-12-03, PR #220 (73467382)** (`data-raw/validation_individuals_loci.R`; critérios C1 a C3 commitados antes,
   ea51f4cb). G_0 fixo com 20, 100 e 500 loci, N = 10 e 25, 50 gerações: tr(G_t)/tr(G_0) a no
   máximo 0,4% de (1 − 1/2N)^(t+1) (C1, limite 5%), diferenças entre L de no máximo 0,5% (C2,
   limite 5%), forma de G mantida (C3, 0,002). 20 loci bastam para a erosão de G. Opção
   futura, não implementada: o modelo infinitesimal com endogamia (Barton, Etheridge & Véber
   2017, Theor. Popul. Biol. 118: 50–73, doi:10.1016/j.tpb.2017.06.001, conferido no
   Crossref), com variância de segregação (G_0/2)(1 − F) pela coancestria dos pais; exige a
   matriz de coancestria (ordem N² por população por geração). Só se os loci ficarem caros,
   por exemplo com populações muito grandes.
2zt. **Motor individual: excesso da covariância realizada sobre a gênica explicado, feito em
   2026-12-04** (post hoc, `data-raw/validation_individuals_realised_g_posthoc.R`; hipótese e
   H1 commitados antes, a6cdcee2; acompanhamento H2 e H3 commitado antes, 1cf87e97). Pais
   sorteados no sítio da mãe, a mãe incluída, então as 2N cópias de um locus são sorteios
   independentes da frequência dos pais: a covariância realizada (n − 1) é não viesada, e a
   gênica com as frequências dos filhos tem esperança (1 − 1/2N) vezes o valor verdadeiro.
   Primeira rodada (L = 20, N = 5 a 100, 1000 a 4000 demes): H1 (a 1% de 2N/(2N − 1)) falhou
   em N = 10 (+1,6%), tolerância menor que o EP (0,5% a 1,3%). Acompanhamento com 50 vezes mais
   demes: parte A (20 loci) e parte B (1 locus, sem desequilíbrio de ligação), todos os desvios
   a no máximo 1,2 EP (H2, limite 3 EP), médias ponderadas −0,03% e +0,02% (H3, z −0,83 e
   0,58). O resíduo da primeira rodada era ruído. Artigo `validation-individuals`.
2zu. **Motor de populações: `immigrant_selection = "two_class"`, feito em 2026-12-04**
   (`data-raw/validation_two_class.R`; critérios T0 a T4 commitados antes, b833ccf4; emenda
   de T2 antes de rodar, d11f1f39, porque a loteria ainda não aceita vários traits: trocada
   por Beverton-Holt com a_ii = 2e-5, depois de o implementador ver um smoke check).
   Investigação prévia: com dois sítios, um trait, W = 1 e ótimos a D = 2 a 4, a fusão
   subestima a divergência do motor individual em até 2,4 vezes, e com Beverton-Holt um sítio
   colapsa em sumidouro adaptado ao outro; a recursão de duas classes reproduz o motor
   individual. A opção guarda residentes e imigrantes como duas classes do fluxo gênico até a
   seleção seguinte (fitness e resposta próprios; crescimento pela média das taxas das
   classes); implementada por subagente Fable, revisada. T0 (FALSE e TRUE idênticos, teste
   do pacote) passa; T1 (loteria, um trait, contra a recursão, 1%) desvios < 0,01%; T2 (dois
   traits, desenho de V7, 1%) ≤ 0,11%; T3 (contra o motor individual, células 2 a 5, 5%)
   ≤ 2,7%; T4 (Beverton-Holt, razão entre populações ≥ 0,5) 0,94 a 0,97. Célula 1 (seleção
   fraca, K = 0,05, D = 2), sem critério: 20% abaixo do motor individual, provavelmente porque
   a identidade dos descendentes de imigrantes dura mais de uma geração (não testado).
   Decisões de implementação: adultos sobreviventes (mortality < 1) e sementes contam como
   residentes; com steps_per_generation > 1 os pesos de fitness não são divididos por passo.
   Loteria com vários traits segue em aberto. Artigo `validation-individuals`.
2zv. **Motor individual: itens C1 a C9 do segundo piloto do IBM do capítulo 1 do Marcos, feito
   em 2026-12-07** (issues #225 a #233; desenho no Box, `docs/ibm_simulation_plan.md` 4.3.1 e
   `docs/ibm_pilot2_design.md` 7). Cada item com critérios commitados antes de implementar e
   rodar, em `data-raw/validation_*.R`: C4 recrutamento por viabilidade (sobrevivência
   independente com probabilidade f, depois loteria uniforme; V0 a V3; PR #234); C1 a C3
   `omega_scale`, `env_var_scale` e `microsites` por sítio e passo (S0 a S3; PR #235); C5
   `plasticity = "natal"` (N0 a N3; PR #236); C7 `natal_site` e `loci_effects_for_G()` (L0 a
   L5, com emenda datada para um trait; PR #238); C8 `sample_individuals(source =
   "snapshot")` (P0 a P6; PR #237); C6 `canalization` (K0 a K3; K3 com margem estreita; PR
   #240); C9 erro de medida, repetibilidade, réplicas e sessões por grupos de sítios (M0, M2
   a M4 passam; M1 falhou em uma de três checagens, tolerância de 1,1 erro-padrão; emenda
   M1′/M3′ antes de rodar passou; PR #239). Abertos: `capacity` por sítio, seleção de
   viabilidade soft, e as funções de médias (`maladaptation()`, `trait_change()`) não veem a
   canalização.
2zw. **Motor individual: canalização nas funções de médias, feito em 2026-12-07** (item 00 (i)).
   A canalização entra como parte não herdável do fenótipo, ao lado da plástica:
   `simulate_individuals()` com `canalization` grava por população o offset, média de
   κ(θ − a − b(e − E0)) sem os desvios ambientais, e a média de (1 − κ)², no último passo e em
   `record_steps` (`canalized`, `canalized_history`, `canalized_keep2`,
   `canalized_keep2_history`). `maladaptation()` usa genético + plástico + offset e escala P
   por (1 − κ)²; `trait_change()` soma o offset à parte plástica (genético + plástico continua
   igual a `within`; com `growth = TRUE` a variância fica G + VE); `sample_individuals()` das
   médias também. Sem `canalization`, saída e resultados idênticos; com κ = 0 e vários traits,
   iguais a 1e-12. Testes K0 a K4 (fenótipo contra as médias dos snapshots, desvio, partição
   sem resíduo, carga) passam. Implementado por subagente Fable, revisado. Limite: a variância
   expressa ignora a variância dos offsets entre indivíduos com κ ou θ diferentes (natal,
   imigrantes canalizados em outro ambiente).
2zx. **Motor de populações: loteria com vários traits, feito em 2026-12-07** (item 00 (ii);
   `data-raw/validation_lottery_mv.R`; critérios LM0 a LM4 commitados antes, 7feac5de).
   Análogos multivariados de cada passo da loteria de um trait: deriva dos sobreviventes
   N(0, G x/ν), sem deriva na seleção, fundadores sorteados uma vez no recrutamento, deriva dos
   recrutas e média ponderada de sobreviventes e recrutas, classes de `"two_class"` depois da
   loteria; `steps_per_generation` ≠ 1 continua erro, agora também com vários traits.
   Implementado por subagente Fable, revisado. LM0 (um trait com loteria e vários traits com
   Beverton-Holt idênticos, teste do pacote) passa; LM1 (dois traits reduzidos a um, 1e-12)
   abundâncias idênticas, médias a 2,2e-16; LM2 (deriva, mortalidade 1, 10%; forma 0,1)
   traço 1,045, forma 0,008; LM3 (mortalidade 0,5, contra rodadas de um trait) traço 1,023,
   forma 0,033; LM4 (desenho de V7, 1%) fusão a ≤ 0,03% de d* e `"two_class"` a ≤ 0,04% da
   recursão, o T2 original de 2zu.
2zy. **Motor individual: `capacity` por sítio e viabilidade soft, feito em 2026-12-07** (item
   00 (iii)). (a) `capacity` de `individual_control()` aceita um valor, um por sítio ou matriz
   sítios × passos, lido como `microsites`; com seleção na sobrevivência o termo de densidade
   usa a capacidade do sítio no passo, e a saída ganha `capacity` só quando não é escalar.
   (b) `recruitment = "soft_viability"` (só com `selection = "fecundity"`, como `"viability"`):
   fecundidade neutra, todos os filhos se desenvolvem no sítio a que chegaram e os microsítios
   são preenchidos por sorteio sem reposição entre todos os filhos do sítio, ponderado por
   f(z, E) (chaves de Efraimidis & Spirakis 2006); os recrutas são min(filhos, microsítios)
   qualquer que seja o fenótipo, e filhos com f = 0 só entram se os de fitness positiva não
   enchem o sítio. Critérios fixados antes (f42b7d06), todos passam
   (`data-raw/validation_individuals_capacity_soft.R`): CP0 (caminhos antigos idênticos) e CP1
   (capacidade constante igual ao escalar) nos testes; CP2, abundância por capacidade 100, 200
   e 400 a menos de 0,03% do run escalar; CP3, capacidade que sobe de 200 para 400 a 0,06% do
   run com 400; SV1 (recrutas = min(filhos, vagas)) nos testes; SV2, média dos recrutas 0,504
   contra 0,5; SV3, variância dentro dos demes 0,493 contra 0,5; SV4, 19,96 recrutas por deme
   com soft contra 15,92 com hard. Implementado por subagente Fable, revisado. Com isso o
   marco 0.17.0 (itens (i) a (iii)) está completo.
2zz. **Motor de populações: `"two_class"` com seleção fraca, investigado em 2026-12-07** (item
   00 (iv); `data-raw/validation_two_class_weak.R`; critérios W0 a W3 commitados antes de
   calcular, 1ec659a9). Só recursões determinísticas; o motor individual é o de T3 de 2zu.
   W0 (classes por geração de chegada com J = 1 iguais à recursão de duas classes) passa, a
   2e-11. W1 (recursão da distribuição dos valores genéticos, o limite contínuo do motor
   individual sem deriva, a 5% nas cinco células) passa: desvios ≤ 0,3%, 1,462 contra 1,458
   na célula 1. W2 (alguma J ≤ 3 a 5% na célula 1) falha: a divergência vai de 1,17 (J = 1) a
   1,30 (J = 3) e para em 1,305 com J grande, contra 1,46; as células 2 a 5 ficam a 5% com
   qualquer J. W3 (pesos de fitness por passo com `steps_per_generation` > 1): nem os pesos
   inteiros nem os divididos, w^(1/g), mantêm a divergência a 5% da de g = 1 em todas as
   células, então o código fica como está, como fixado. Análise post hoc declarada (P1): na
   recursão de distribuição a variância genética dentro do sítio fica muito acima de G (0,19
   contra 0,05 na célula 1), porque o fluxo gênico vira variância herdável; a recursão de
   duas classes com essa variância passa do ponto (1,63). Interpretação: a lacuna combina
   linhagens que persistem e variância inflada pelo fluxo; só a distribuição inteira a fecha,
   e uma opção com mais classes não compensa. Para seleção fraca com fluxo gênico, usar o
   motor individual. Limite documentado em `evolution_control()` e no NEWS.
2zza. **ABC dos anuros com nichos que evoluem, feito em 2026-12-07** (pedido para o caso 2 do
   esqueleto v2 do manuscrito, decisão D4; `data-raw/abc_anurans_evolution.R`; hipóteses H-E1 a
   H-E4 commitadas antes de rodar, 7de87b9d). Quatro modelos, competição (sim/não) × nicho (fixo
   ou evoluindo por `evolution_control(genetic_var = G, env_var = 4)`, log10 G ~ U(-1, 2,5));
   10.000 corridas por modelo, 200 pseudo-observações, 500 árvores, 94 min em 16 núcleos. As
   quatro falham. H-E1 (erro da escolha entre nicho fixo e que evolui ≤ 0,20): 0,36. H-E2 (log10
   G com R² ≥ 0,5 e cobertura 0,85 a 0,95): R² 0,29, cobertura 0,91. H-E3 (um dos quatro modelos
   com probabilidade ≥ 0,75 nos dados): o maior é competição com nicho que evolui, 0,59;
   indefinido. H-E4 (MPD com p ≥ 0,05 nas duas cidades sob nicho que evolui): 0,000 e 0,008.
   Competição contra ausência de competição segue fácil (os erros entre os quatro modelos são
   quase todos entre nicho fixo e que evolui). inter_max 0,53 (0,30 a 0,75), contra 0,57 (0,35 a
   0,95) com nicho fixo; diferença post hoc sem critério: log dispersão −3,19 (−3,93 a −1,15)
   contra −1,05. Interpretação: incidência em 40 lagoas, com estas estatísticas, não informa sobre
   a evolução do nicho. Seção nova na vignette("abc") e D4 do `paper/esqueleto-v2.md` atualizados.
2zzb. **Inferência conjunta nas duas escalas, feita em 2026-12-07** (item D7 (ii) do
   `paper/esqueleto-v2.md`; `data-raw/abc_joint_scales.R`; hipóteses J1 a J5 commitadas antes de
   rodar, fb11093c). Doze espécies na grade do caso 1, triagem (SS) contra prioridade (PM, pares
   com probabilidade p_pri ~ U(0,05, 0,5) e coeficiente 1 a 1,5 vez o intraespecífico), em dois
   mundos (nicho que evolui, com os priors de G, Ne/N e V_E do item viii, ou fixo); quatro
   tabelas de 10.000 corridas mais 1.000 de teste, 500 árvores, 27 min em 16 núcleos.
   Estatísticas: comunidade (C), mais `population_stats()` de 5 ou 20 indivíduos por população,
   ou das médias e variâncias verdadeiras (oráculo). Erro da escolha SS × PM em 2.000 corridas de
   teste, mundo que evolui: C 0,249, C+P5 0,244, C+P20 0,244, oráculo 0,247; mundo fixo: 0,224,
   0,226, 0,232, 0,219. J1 (queda ≥ 5 pontos de C para C+P5): 0,5 ponto, falha. J2 (C+P20 ≥ 2
   pontos abaixo de C+P5): 0, falha. J3 (controle, queda < 2 pontos no mundo fixo): −0,15 ponto,
   passa. J4 (PM com p_pri ≤ 0,25, n = 461; queda ≥ 5 pontos): 0,419 para 0,395, 2,4 pontos,
   falha. J5 (log10 G com R² ≥ 0,5 com C+P5 e < 0,5 só com C): 0,95 e 0,93 com C+P5, mas já 0,67
   e 0,69 só com C, falha pela segunda metade. Leitura: os indivíduos medidos não ajudam a separar
   triagem de prioridade, nem com o oráculo, então o limite está nas estatísticas de comunidade e
   na sobreposição dos modelos, não no tamanho da amostra; eles servem aos parâmetros evolutivos
   (log10 V_E de ~0 para 0,77 a 0,81; Ne/N de ~0 para 0,37 a 0,49; G de 0,68 para 0,94).
   Ressalva post hoc: o R² de G só com C usa os ótimos ancestrais como traço em `summary_stats()`,
   informação que um estudo de campo não tem (a mesma ressalva do item viii).
2zzc. **Benício et al. (2021) como um modelo gerador, etapa 0, feita em 2026-12-08** (estudo de
   caso biogeográfico para a JBI; `data-raw/benicio_unified.R`; critérios B0.1 a B0.3 fixados no
   plano aprovado antes de rodar). Gerador em quatro camadas: pool GeoSSE (`diversitree`, só em
   data-raw) de 248/ρ pontas com 248 mantidas, modo reprodutivo em três estados por `trait_mk()`,
   montagem nas 14 áreas reais com filtro f contra modos não-poça no interior, detecção em três
   visitas. Oito modelos (taxa eq/fast × história sym/coast × filtro none/filter), 1.000 corridas
   de referência mais 250 de teste por modelo, 32 estatísticas tiradas das análises do artigo,
   13 min em 16 núcleos. B0.1: erro entre os 8 modelos 0,586 (acaso 0,875; critério < 0,30),
   falha; marginais: taxa 0,117 (passa), história 0,377 (falha, perto do acaso de 0,5), filtro
   0,245 (falha). Com a história fundida (taxa × filtro), 0,337, ainda acima de 0,30. B0.2 no
   modelo completo: R² de log_s_ratio 0,23, log_d_asym −0,03 e f 0,45 (falham), log10_q 0,66
   (passa); m 0,91, log_d 0,85, p_det 0,55, turnover 0,53. B0.3: Pyron e Feng escolhem o mesmo
   modelo (fast_sym_filter, 0,49 e 0,48), passa, mas a etapa 1 depende de B0.1 e B0.2. Leitura:
   pelo critério só o fator taxa (sA > sB contra sA = sB) é identificável como escolha de modelo;
   a origem na costa com dispersão assimétrica não se separa da simétrica com estas estatísticas,
   e o filtro fica no limite. Diagnóstico à parte: os dados reais caem na borda das simulações em
   MPD total (posição 0,00), DR por região (0,97 a 1,00) e MPD das áreas da costa (0,01), ou seja,
   o gerador ainda não reproduz a forma da árvore real; a etapa 1 pediria esse ajuste de qualquer
   modo.
2zzd. **Benício como modelo gerador, etapa 0 revisada (0b), feita em 2026-12-08** (após 2zzc;
   `data-raw/benicio_unified.R`, revisão commitada antes de rodar em 31a39192, critérios B0.1 a
   B0.3 inalterados). Duas mudanças: pool GeoHiSSE (`hisse::SimulateGeoHiSSE`, só em data-raw)
   com duas classes de taxa ocultas em todos os modelos (multiplicador k até 10), que corrigiu a
   forma da árvore (MPD total real passou da posição 0,00 para dentro da nuvem simulada; DR
   também), e estatísticas novas de história (distância ao parente mais próximo do outro lado,
   sinal de região) e de filtro (proporção de poça e não-poça detectadas no interior, incidência
   das de poça). As do Mk de região (`ape::ace`) e a incidência das não-poça no interior faltaram
   em mais de 5% das corridas e saíram; ficaram 37 estatísticas. Corridas completas 1.056 a 1.163
   de 1.250 por modelo (menos nos modelos com taxa diferente e filtro). Resultado: B0.1 erro entre
   os 8 modelos 0,616, falha; marginais taxa 0,130 (passa), história 0,420 (falha), filtro 0,263
   (falha); taxa × filtro com a história fundida 0,352. B0.2: log_s_ratio 0,23, log_d_asym −0,08,
   f 0,28 (falham), log10_q 0,64 (passa). B0.3 passa (fast_sym_filter, 0,42 e 0,44). Leitura: o
   padrão da etapa 0a se repete com uma árvore realista e estatísticas dirigidas à história, então
   o limite parece estar no desenho (14 áreas, 112 espécies, incidência e árvore), não no gerador:
   a especiação dependente da região se separa como fator mesmo contra heterogeneidade oculta de
   taxa, mas sem estimar a magnitude; origem na costa com dispersão assimétrica não se separa; o
   filtro fica perto do limite e piorou. Não revisar de novo sem uma estatística nova com
   justificativa a priori (evitar caminhos que se bifurcam).
2zze. **Benício como modelo gerador, etapa 1, feita em 2026-12-08** (após 2zzd;
   `data-raw/benicio_unified.R` com STAGE=1; critérios S1.1 a S1.3 commitados antes de rodar em
   57f64e3c). Só o fator taxa: dois modelos (sA = sB contra sA > sB), com história (assimetria de
   dispersão, raiz) e filtro como parâmetros incômodos; 3.000 corridas de referência mais 500 de
   teste por modelo (3.164 e 3.079 completas de 3.500), 37 estatísticas, 15 min em 16 núcleos.
   S1.1: erro de teste 0,108 (eq 0,108, fast 0,109), passa. S1.2: Pyron escolhe sA > sB com
   probabilidade 0,72, Feng 0,67; concordam. S1.3 (200 vizinhos mais próximos ressimulados): 11 de
   37 estatísticas reais fora da faixa de 5–95% (número de espécies, parente mais próximo da costa
   para o interior, proporção de não-poça no interior, DR do interior e diferença de DR, MPD e
   MNTD da costa, MPD total, Jaccard dentro do interior e entre regiões); por acaso seriam cerca
   de 4. Posteriores (modelo fast, Pyron; mediana e intervalo de 90%): log10_q −1,70 (−2,67 a
   −1,04), m 0,29, log_d −0,53, p_det 0,77, log_s_ratio 0,74 (só direção; R² 0,23 na 0b), f 0,79
   e log_d_asym 0,77 (não identificáveis na 0b, não interpretar). Ressalva registrada: o B0.3 das
   etapas 0a e 0b já tinha olhado os dados reais e apontado sA > sB, então a direção não era cega.
   Leitura: a escolha concorda com a conclusão do artigo (especiação maior na costa), mas o PPC
   mostra desajuste em 11 estatísticas, concentrado no interior e na costa, e o modelo não
   reproduz bem os dados; a conclusão vale condicionada a esse desajuste. O q posterior fica na
   metade de cima do prior, o que não sugere conservação forte do modo reprodutivo; é
   interpretação, sujeita ao mesmo desajuste.
3. **DAMOCLES:** a validação S3 com o ClaDS2 está feita (PR #113), e a verossimilhança
   integrada sobre configurações entrou no pacote como `damocles_samples(integrate = TRUE)`
   (PR #161, 2026-11-22): ajusta uma vez as taxas que maximizam a média das verossimilhanças
   das amostras do posterior e testa contra taxas constantes por LRT. Foi o teste mais poderoso
   no S3, com o tamanho mantido. O S4 (calibração das partições aleatórias) foi fechado sem
   rodada própria, com a evidência do S1: χ² como teste principal, bootstrap paramétrico como
   robustez e partições só como diagnóstico (uma rodada focada custaria ~800 horas-núcleo).
   Plano do artigo em `dev/plano-artigo-damocles.md`. O proxy de persistência por traits (ideia do Januário)
   foi testado com TetrapodTraits, longevidade e ocupação dinâmica no NAAMP (PR #120,
   2026-11-19); nota enviada ao Januário em 2026-11-19, aguardando a reunião.
4. **Delatorre et al. (2015):** experimento virtual feito (local, `dev/delatorre2015/`, fora
   do git). Sorting no ambiente medido é descartado; sorting em eixo não medido contra
   neutralidade fica em aberto com as estatísticas do artigo, e a matriz de espécies
   resolveria (correlação entre espécies e primeiro eixo dos resíduos). Matriz pedida aos
   autores em 2026-11-17.
5. **Fase 4 da especiação:** comparação com o gen3sis e o MESS, só em `data-raw`.
6. **Pendentes de decisão do usuário:** issue #56 do RPANDA e e-mail à Melissa Guzman (não
   enviado); nome final e modos de `simulate_diversification()`; sugestões do ECY25-0086.


2zzf. **Forma da árvore como fator do desenho (treeshapesim), feita em 2026-12-08** (após 2zze;
   `data-raw/abc_lambda_shape.R`, critérios commitados antes de rodar em b1216fbf; Apêndice S1 do
   manuscrito v2, `paper/appendix-s1.qmd`). Desenho de `abc_lambda.R` numa grade 2 x 2 de beta
   (0, -1) x c (0, -1), com uma árvore nova por simulação; 10.000 + 200 por célula, cerca de 2,5 min
   cada em 16 núcleos. T1 falhou: lambda não recuperável em nenhuma célula ou visão (R2 máximo
   0,28, com os ótimos simulados). T2 falhou: na visão niche, 0,245 (Yule) contra 0,091 (beta -1,
   c 0), diferença 0,154, mas intervalos de bootstrap sobrepostos. T3 misto: c = -1 aumentou R2 só
   com beta = -1. B1 passou: as 9 combinações de shape_grid(30) ficaram a até 0,25 dos alvos de
   gamma e Colless. B2: gamma da árvore de Pyron com 112 espécies (-4,53) nunca em árvores Yule,
   em 53% com amostragem de 0,2 e em 96% com c = -1; Pyron 248 dá -6,12, Feng 112 dá -1,68 (o
   arquivo do Feng com 248 não tem comprimentos de ramo). treeshapesim 0.3.0 (DOI
   10.5281/zenodo.24510552) citado como ferramenta do desenho em 2.2, na Discussão e no Apêndice S1,
   fora do resumo.

2zzg. **Nulo de forma da árvore para o caso Benício, feito em 2026-12-08** (após 2zzf;
   `data-raw/benicio_null_shape.R`, critérios commitados antes de rodar em ecbb56ea; seção S1.3
   do Apêndice S1). Árvores de 248 pontas do treeshapesim (`sim_tree_target()`) com gamma e
   Colless de Yule ou da árvore de Pyron (-6,12 e 3,02), região como caráter anagenético sem
   efeito sobre a especiação, demais camadas da etapa 1; 500 nulos por célula; floresta da etapa 1
   reajustada nas tabelas salvas. R0 passou (erro 0,108; reais fast 0,71 e 0,66). N1: não robusto,
   falso positivo (fast com P >= 0,67) em 38,9% sob a forma real (IC 34,6–43,2%), 35,4% com
   P >= 0,72. N2 passou: Yule 23,7% (20,1–27,6%). N3: o gamma carrega o aumento (gamma real com
   Colless de Yule 37,1%; Colless real com gamma de Yule 26,1%). A linha de base de Yule acima do
   erro de teste vem do desajuste entre o nulo e os modelos de treino. Resumo, Resultados e
   Discussão do caso 2 rebaixam "costa mais rápida" para não sustentado.
   N4 (critério commitado em 7c562474 antes de rodar): nas rodadas eq de teste da etapa 1
   (n 492), falso positivo geral 9,6%, e por gamma observado 6,5% (< -6), 9,3% (-6 a -3, faixa
   da árvore de Pyron), 8,0% (-3 a 0), 16,7% (>= 0); poder 81–90% em todas as faixas. Veredito:
   o excesso do nulo vem do modelo de região mal especificado (anagenético, sem classes ocultas),
   e a forma real só piora esse erro; o texto foi reenquadrado de "a forma sozinha produz o
   apoio" para "não robusto à má especificação, agravado pelo gamma real".
2zzh. **Modelo de Durães et al. (2016), feito em 2026-12-08** (insetos de riacho com duas
   fases de dispersão, também usado por Valente-Neto et al. na Freshwater Biology com uma rede
   observada; `data-raw/validation_duraes2016.R`, critérios commitados antes de rodar em
   c176f7a6; seção no apêndice de replicações). Novas opções em `simulate_individuals()`:
   `stage_kernels`, `recruit_survival`, `recruit_mortality` e `fecundity_draw = "fixed"`
   (padrões idênticos aos de antes, sorteio a sorteio). Rede de 30 sítios de `river_network()`
   (5 confluências), 200 réplicas por cenário. D1 9/9 e D2 3/3 passaram. D3: 3 de 6; (a), (b) e
   (e) passaram; (c) falhou por pouco (0,031 contra 0,029); (d) falhou (nicho no gradiente todo
   plano com dispersão forte, -0,001); (f) falhou só no nicho de cabeceira (4,67 contra 4,86).
   Leitura não testada: a dispersão forte apaga o efeito da conectividade também sob nicho.
   Falta, se houver interesse: a rede e os dados de campo de Valente-Neto et al.
2zzi. **Equivalência com o código publicado de Durães et al. (2016), feita em 2026-12-09**
   (após 2zzh; código no SI de Valente-Neto et al. 2018, sem licença, lido e rodado do disco
   do usuário, nunca copiado; `data-raw/equivalence_duraes2016.R`, critérios em 4a547a35).
   R0 com nosso sorteio sem reposição falhou (riqueza 45,9% dentro, +0,07 a +0,35 espécie;
   abundância 94,4%). Post hoc 1 (o sorteio deles trocado por sem reposição, 89bd985d):
   tudo passou. Nova opção `individual_control(microsite_draw = "with_replacement")`; post
   hoc 2, estrito (956d78ef): tudo passou (100%, 99,6%, 9/9). D3 refeito na rede, ambiente e
   kernels do código deles (post hoc, `THEIR_NETWORK=TRUE`): 4/6 com amplitude 0,3 e 5/6 com
   0,7; (d) passa, (f) falha nas duas. O kernel larval do código deles quase não manda larvas
   rio abaixo. Falta: os dados de campo de Valente-Neto et al. (não estão no SI).
2zzj. **`neutral_correlograms()`, protocolo de Diniz-Filho et al. (2012, Oikos), feito em
   2026-12-10** (função, não validação, a pedido do usuário). Correlogramas de Moran's I por
   espécie (teste por aleatorização, igual a `spdep::moran.test()`), distância de Manhattan
   entre correlogramas, correlação entre abundâncias e Mantel entre as duas, nas
   abundâncias e, com `env`, nas preditas pela fração espacial pura de uma partição por RDA
   com PCNM (truncamento padrão na maior aresta da árvore geradora mínima, autovetores com
   I > 0,1 na primeira classe; frações iguais a `vegan::varpart()`). `plot_neutral_correlograms()`
   em ggplot2. Sem dependências novas.
2zzk. **Issues #270 a #274 da análise temporal de anfíbios, feitas em 2026-12-11** (PRs #275 a
   #279). `observe_detection(availability = )` (A0 a A2 passam; PR #275) e `visits` por passo
   ou por sítio e passo, com a correção de `series` com um sítio ou uma espécie (B0 a B2
   passam; PR #276); `draw_trait_means()`, normal ou lognormal com a média e o erro-padrão da
   espécie (PR #277); em `summary_stats()`, `temporal_pairs`, `baseline` e `trajectory`,
   desligados por default (T0 a T6; T4, direcionalidade com Sørensen, falha contra o ecotraj
   1.2.2 porque ele descarta por arredondamento triângulos planos; emenda T4b concorda em
   2e-9; PR #278); `temporal_null()` com `"permute"`, `"shift"` e `"communities"` (N1 a N6;
   erro tipo I 0,044 a 0,055 com séries trocáveis, poder 1,0 contra mudança direcional; com
   séries autocorrelacionadas não circulares, `"shift"` rejeita em 0,99 ou mais, então só
   preserva o nível com séries trocáveis ou circulares; PR #279). Critérios commitados antes
   de implementar em `data-raw/validation_detection_*.R`, `validation_temporal_incidence.R`
   e `validation_temporal_null.R`. `ecotraj` em Suggests. #272 e #273 por subagente Fable.
2zzl. **`observe_detection(step_availability = )`, issue #282, feito em 2026-12-12.** Disponibilidade
   por passo, comum a todas as visitas do passo (emigração temporária do robust design; Kendall et
   al. 1997), um valor, um por espécie ou uma matriz sítios x espécies; ausências reversíveis, sem
   mudar as abundâncias verdadeiras. Substitui a edição de `sim$history` à mão no ABC dos anuros de
   poça. Critérios S0 a S4 commitados antes de implementar
   (`data-raw/validation_detection_step_availability.R`); todos passam.
2zzm. **Critérios para deixar de ser experimental e germinação com sinal ambiental, feitos em
   2026-12-12** (pedido do usuário). Artigo `experimental` com seis critérios fixados antes de
   avaliar qualquer função: E1 documentação, E2 testes (100% das linhas, erros de entrada, um
   resultado exato), E3 interoperabilidade (ou recusa documentada com razão, não "not yet"),
   E4 validação com critérios prévios registrada no apêndice, E5 convenções artigo × código,
   E6 interface estável por uma versão menor. `dormancy_control()` cumpre E1 e E2; falta E3
   (sem `evolution`, loteria, seleção de hábitat, IBM), E4 (Wisnoski & Shoemaker 2022: W4
   falha, W5 mal especificado, não está no apêndice), E5 (s versus s(1−g); formas dos sinais
   sem contraparte publicada). Issue #284: `env_cue` e `germination_min`, g_i(x,t) = g_min +
   (g_i − g_min)·r_i(x,t)/r_max,i, só via `simulate_metacommunity()`. Validação do storage
   effect (taxas de invasão com e sem banco sob ambiente flutuante) e covariância ℰ–𝒞 ficam
   para depois, com critérios a fixar. Demais funções experimentais ainda não avaliadas.
2zzn. **Validação do storage effect da germinação com sinal ambiental (#284), feita em
   2026-12-13** (pedido do usuário). Critérios D0–D5 fixados e commitados antes de rodar
   (6ced65f4), em `data-raw/validation_dormancy_storage_effect.R`: duas espécies espelhadas
   (ótimos 35/65, sigma 15, r_max 20), α = 0,01 intra = inter, E iid Uniform(20, 80), dois
   sítios sem dispersão, transições determinísticas. Storage effect medido por permutação da
   competição no tempo (Ellner et al. 2016), invasor menos residente. Todos passam: D0
   equivalência com ambiente constante (diferença 0, sorteios idênticos); D1 engine = modelo
   de planta anual de Chesson (1994), erro 1e-15; D2 Δ ≈ 0,41 e taxas de invasão ≈ 0,41 nas
   duas espécies; D3 germinação constante na média: |Δ| ≤ 0,0012; D4 Δ = 0 exato com s = 0 e
   sem banco, Δ(0,5) = 0,37 < Δ(0,9); D5 espécies idênticas Δ = 0, distância 10 Δ = 0,07.
   Observações: com s = 0 o residente cai abaixo de 1e-6 em alguns passos (não era critério;
   taxa de longo prazo ≈ 0); sem banco a taxa de invasão 0,031 passou perto do limite 0,042.
   Teste novo em test-dormancy.R (equivalência com a recursão). Fora: ruído demográfico,
   storage effect espacial, helper da covariância ℰ–𝒞 (fica aberto na #284).
2zzo. **`storage_effect()`, helper da covariância ℰ–𝒞 e do storage effect (#284), feito em
   2026-12-13** (pedido do usuário). Critérios H1–H6 fixados e commitados antes de implementar
   (1199d99d), em `data-raw/validation_storage_effect_helper.R`. A função calcula, por espécie
   e a partir do estado registrado, ℰ = log(λg), 𝒞 = log(1 + Σ α g T) e log ρ do modelo de
   planta anual com banco; devolve cov e cor de ℰ e 𝒞, r̄, r̄# (competição permutada no tempo
   dentro de cada sítio) e a componente r̄ − r̄#. Todos passam: H1 reproduz o Δ do D2 da
   validação anterior (diferença 1,7e-16); H2 ρ = T(t+1)/T(t) do motor (4e-16); H3 componente
   ≤ 1,5e-16 com s = 0 e sem banco, 0 com ambiente constante (cov = 0); H4 cov do residente
   ≈ +1,7 contra ≈ −1,1 do invasor; H5 entradas recusadas (loteria, evolução, distúrbio,
   perda do banco, ataque trófico, `cue_half`); H6 testes, pkgdown, srr G5.4a, Chesson 1994 e
   Ellner et al. 2016 em CITATION. Fora: fatores de escala de Ellner para espécies
   assimétricas (com o usuário), passos com semeadura, storage effect espacial. Fecha a #284.
2zzp. **E5 de `dormancy_control()` cumprido, feito em 2026-12-13** (pedido do usuário). Seção
   Conventions na ajuda: sobrevivência no banco segue a eq. 4 de Wisnoski & Shoemaker (2022),
   s, e não o código deles, s(1 − g), reproduzível com `survival = s(1 − g)` e germinação
   constante; sementes entram antes da germinação, não direto no banco; as formas de
   `cue_half` e `env_cue` são escolhas do pacote. Artigo experimental: E5 cumprido, faltam
   E3, E4 e E6.
2zzq. **E3 de `dormancy_control()`, parte a, feito em 2026-12-13** (pedido do usuário).
   `habitat_selection` agora funciona com banco: o emigrante compara g w + (1 − g) s, com
   competição de g(N + D); teste com caso em que a regra muda o destino (só ativos: sítio 2;
   com banco: sítio 1), conferido à mão. Recusados por desenho, com razão no erro e na ajuda:
   loteria (o banco liberaria microsítios de adultos; os adultos sobreviventes já armazenam) e
   `env_cue` em `mc_dynamics()` direto (recebe taxas, não nichos). `simulate_individuals()` fora
   do E3 (não é motor em que o banco se encaixa). Opções conferidas que já funcionavam:
   imigração multinomial, distúrbio, extirpação, `dispersal_time`, `dispersal_site`,
   `disperser_survival`, `env_time`, `pool_from`, trophic estocástico e Ricker. Falta só
   `evolution` (E3b, fase 1 com critérios V1–V6 a fixar).
2zzr. **E3 de `dormancy_control()`, parte b (fase 1): banco com evolução, feito em
   2026-12-19** (pedido do usuário). Critérios V1–V6 fixados e commitados antes de implementar
   (f864bd90), em `data-raw/validation_dormancy_evolution.R`; implementação por subagente Fable.
   O banco guarda a própria média genética; no início do passo ativos e dormentes juntam pela
   média ponderada, a divisão passa a média às duas partes (sem drift da divisão); só os ativos
   sofrem seleção, drift e fluxo gênico. Todos passam: V1 g = 1 idêntico a sem banco; V2 motor =
   recursão (médias 6e-14, totais 2e-15); V3 tempo até metade da defasagem 18 passos sem banco,
   49 com g = 0,3, 96 com g = 0,1 (Templeton & Levin 1979; Hairston & De Stasio 1988); V4
   população só com banco volta com a média do banco (53,33), não do pool (50,38); V5 recusas
   nomeadas; V6 ajuda, NEWS, testes, CITATION. Escolhas: drift desligado em V2–V4 (`ne_ratio =
   Inf`, `founder = FALSE`); V2 em dois sítios desacoplados (landscape_implicit exige 2); V3 com
   300 passos de burn-in no ótimo inicial. Fase 2 pendente: variância dinâmica, loci, vários
   traços, `immigrant_selection`; habitat_selection com evolução segue recusado.
2zzs. **E3 de `dormancy_control()`, parte c (fase 2): banco com variância dinâmica, loci,
   vários traços e `immigrant_selection`, feito em 2026-12-20** (pedido do usuário). Critérios
   P1–P6 fixados e commitados antes de implementar (d164a18b), em
   `data-raw/validation_dormancy_evolution_2.R`; implementação por subagente Fable. O banco
   guarda variância, desequilíbrio, frequências alélicas ou vetor de médias; a junção é a média
   ponderada, como no fluxo gênico (sem termo entre médias); em "two_class" o banco conta como
   residente (fração q N / (N + D)). Todos passam: P1 idêntico com g = 1 nas 7 variantes; P2
   1e-13; P3 0 exato; P4 loci, junção exata e memória genética (mediana 22 passos sem banco, 53
   com banco, 20 de 20 réplicas); P5 refundação e classes. Desvios declarados no script e
   aceitos pelo usuário em 2026-12-20: P2 rodou em dois desenhos (Ne enorme, sem drift da média;
   Ne = 1 com os mesmos desvios na recursão), porque Ne finito sempre deriva a média; P3 rodou
   com transições aleatórias e recursão condicionada aos N e D do motor, porque o modo
   determinístico (`trophic_control()`) recusa vários traços, teste mais fraco que o
   pré-registrado. Com isso o E3 fica cumprido: restam recusas por desenho (loteria, `env_cue`
   em `mc_dynamics()`) e limitações de outras funções (habitat_selection com evolução;
   `trophic_control()` com vários traços, loci, `immigrant_selection`, `variance_selection`).
   Faltam E4 (Wisnoski: W4 e W5) e E6.
2zzt. **E4 de `dormancy_control()`: rodada 2 da replicação de Wisnoski & Shoemaker (2022),
   feita em 2026-12-20** (pedido do usuário). Lido o código deles (metacom-seedbank, só leitura):
   além da sobrevivência s(1−g), ótimos igualmente espaçados, abundâncias iniciais Poisson(0,5)+1
   e semeadura também no banco (não possível no nosso motor). Critérios W4′ e W5′ fixados antes
   (772cbf9c), 10 paisagens novas, 20 taxas, g 0,1/0,2/0,3/0,5/1, s 0,5/0,99, duas convenções.
   W4′ passa (convenção do artigo: −3,9 espécies em 10⁻⁵, +20,5 em d ≥ 10⁻²; a falha da rodada 1
   veio do limite 10⁻⁴); W5′(b) passa; W5′(a) falha com s do artigo (g 0,2: gama zero em 1 de 10
   paisagens) e passa com s(1−g) do código (10 de 10). O usuário contou o E4 como cumprido em
   2026-12-20, com a falha explicada pela convenção (E5). Registrado no apêndice técnico
   (`#wisnoski2022`) e na tabela de replicação. Começa o período do E6: cumprido se a interface
   não mudar até a minor seguinte à 0.19.0.
2zzu. **Bloqueadores técnicos do CRAN, itens (c) a (e) do levantamento da 1.0.0, feitos em
   2026-12-20** (pedido do usuário). (c) `Remotes` saiu do DESCRIPTION; `treeshapesim` e
   `cmdstanr` ficam em `Suggests` com `Additional_repositories` (os dois publicados no
   r-universe, conferido), e os workflows do CI passam a buscá-los com `extra-repositories` do
   `setup-r`. Dois exemplos sem guarda (`evolution_control()`, `paint_regimes()`) passaram a
   `@examplesIf`, e seis arquivos de teste ganharam `skip_if_not_installed("treeshapesim")`
   antes de cada uso. `.Rbuildignore` ganhou `^\.claude$` (o build local levava as worktrees:
   1,2 GB) e `^cran-comments\.md$`. (d) `R CMD check --as-cran` local, R 4.6.2: com todos os
   Suggests, 7,5 min (testes 170 s, exemplos 47 s, 138 s com `--run-donttest`; o exemplo mais
   lento é `plot_node_test()`, 70 s, em `\donttest`); sem `treeshapesim` e `cmdstanr`, 6 min,
   0 erros e 0 avisos (97 testes pulados). Abaixo dos 10 minutos, então nenhum teste foi movido
   para `skip_on_cran()`. (e) `cran-comments.md` escrito. As NOTEs: submissão nova (com os dois
   Suggests fora do CRAN, disponíveis pelo `Additional_repositories`), "large components" da
   versão de desenvolvimento (some na 1.0.0) e a do pandoc, só local. Faltam `rhub` e
   `win-builder` (enviam ao e-mail do mantenedor: na hora da submissão), e os itens (a), (b),
   (f) e (g).
2zzv. **Erro no gradiente de seleção de `trophic_control()` com `trait_attack` e
   `interference`, corrigido em 2026-12-20** (achado pela auditoria E1–E5 das funções
   experimentais, pedido do usuário). O ganho é c·I/(1 + c·B + qN); sua derivada em c é
   I(1 + qN)/(...)², mas o código usava I/(...)², certo só sem interferência. Com interferência
   o gradiente saía errado (−0,64 contra −0,23 numa teia de três espécies; com `handling = 0`,
   sinal trocado), sem aviso. Corrigido o código e a equação do help; teste novo compara o
   gradiente com a diferença central da taxa de crescimento de um mutante escrita à mão (falha
   com o código antigo nos dois casos com interferência). Nenhum script de `data-raw` nem
   artigo usa `trait_attack` com `interference`, então nenhum resultado registrado muda.
2zzx. **`dispersal_lineages()`: E1, E2 e E5, e recusa de `evolution`, em 2026-12-20** (pedido do
   usuário, item (a) do levantamento da 1.0.0; subagente Fable). Os quatro motores param quando
   `evolution` vem com linhagens (antes rodava em silêncio, cada linhagem evoluindo seu ótimo;
   decisão de projeto: as linhagens de uma espécie compartilham o traço), por um atributo
   `"dispersal_lineages"` em `dispersal`, `alpha` e `traits`. A árvore de `traits` é refeita
   com as linhagens como politomia de ramos de comprimento zero. Novos erros: nomes de
   linhagens que colidem, `traits` com nomes de linha errados, `alpha` com NA ou negativo.
   Help com equações, intervalos, pressupostos, limites e Conventions; DOI de McPeek et al.
   (2024) conferido. `validation_mcpeek2024.R` refeito em memória: resultados idênticos. O E3
   fica pendente das combinações de seleção de habitat e loteria, que entram com o E3 de
   `trophic_control()`; a avaliação no artigo das funções experimentais fica para então.
2zzy. **E1 a E5 de `adaptive_dynamics()`, cumpridos em 2026-12-20** (pedido do usuário, item (a)
   do levantamento da 1.0.0; subagente Fable). Dois erros corrigidos (zero na borda da grade
   perdido; curvatura nula classificada pelo arredondamento, agora "degenerate" com o argumento
   `tol`), colunas `curvature` e `convergence`, validação de entradas, aviso quando W(x, x) não
   é zero, help com equações, pressupostos, limites e Conventions. E4 com critérios fixados
   antes (930f17de): limiar de ramificação de Dieckmann & Doebeli (1999), B1–B6 passam
   (`validation_adaptive_branching.R`); Guariento em K novos com o passo logístico exato,
   A1′ e A2′ passam, com viés constante de +0,004 em x* e 11 avisos de W(x, x) ≠ 0 (residentes
   fora do equilíbrio). O usuário contou o E4 como cumprido. Registrado no apêndice técnico
   (`#adaptive`) e no artigo das funções experimentais. Começa o E6.
2zzw. **E1 a E5 de `trophic_levels()` e `trophic_stats()`, cumpridos em 2026-12-20** (pedido do
   usuário, item (a) do levantamento da 1.0.0; auditoria e trabalho por subagente Fable).
   `trophic_levels()` recusa taxas negativas ou não finitas, diagonal positiva e nomes
   repetidos; `trophic_stats()` aceita `mc_data`, confere `levels` e todos os passos, e recusa
   por projeto `food_web_dynamics()` (um sítio, uma população por nível) e a lista de
   `mc_dynamics()` (sem nomes nem ajustes). Equação, convenções (cadeia mais curta, Williams &
   Martinez 2004, conferido no Crossref e no resumo) e limites no help. E4 por software
   independente: igraph (agora em Suggests) em 200 teias aleatórias, idêntico. Começa o
   período do E6 até a minor seguinte à 0.19.0.
2zzz. **E3 de `trophic_control()`, PR A (evolução), em 2026-12-20** (pedido do usuário: implementar
   o E3 em vez de recusar). Critérios T1–T11 fixados antes (db0afa48, desenho em três PRs:
   A evolução, B loteria, C seleção de habitat). PR A: vários traits, `loci`,
   `immigrant_selection` (`TRUE` e `"two_class"`) e `variance_selection` (só direcional);
   consumidores sem seleção ambiental; `trait` e `range` por função em `trait_attack`; dois
   defeitos corrigidos (ramos mv e loci sem seleção trófica; `deterministic` com
   `immigrant_selection`). T1–T5 passam (17 de 17). Desvios aceitos pelo usuário: T2 ecológico
   (o critério só vale com G23 = c G12 / G11), T5 em indivíduos; T2 falhou na primeira rodada
   por erro no wrapper da validação (r_max em todos os eixos), corrigido sem mudar critério;
   T1(b) post hoc com consumidor persistente (mortalidade 0,2) passa. Implementação do
   subagente Fable. Faltam PR B (T6, T7) e PR C (T8–T10); o registro no apêndice e no artigo
   das funções experimentais vem com a PR C.
2zzza. **E3 de `trophic_control()`, PR B (loteria), em 2026-12-20.** `trophic` com
   `recruitment = "lottery"`, com e sem `evolution`: os microsítios limitam só as espécies
   basais e os consumidores ficam fora deles (escolha do pacote, sem modelo publicado por
   trás; decisão do usuário). Adultos basais sobrevivem com (1 - mortality) exp(-p dt), a
   prole basal disputa as vagas, consumidores recrutam todos sem sorteio; sobreviventes e
   prole recebem a resposta trófica; `deterministic = TRUE` ganha a loteria de campo médio
   (`lottery_expected()`); `basal = "ricker"` com loteria é erro documentado e `dormancy` com
   loteria segue recusada. T1 com loteria (a, b) e T6 (a–e) passam na primeira rodada (25 de
   25 com T1–T5, que ficaram idênticos); T7 em testes unitários. Desvios para o usuário
   aceitar: T1(b) não se forma sem evolução (`trait_attack` exige `evolution`); em T6(d) a
   rodada com ataque 0 começa sem o predador (sem presa ele seria basal e não caberia nos
   microsítios). Cobertura fraca a declarar: em T1 com um trait o consumidor resta em 1 de 25
   sítios no passo 150; em T6(d) a prole basal enche os microsítios nos 200 passos, então a
   queda do total não aparece. Implementação do subagente Fable. Falta a PR C (T8–T10), com
   o registro no apêndice e no artigo das funções experimentais.
2zzzb. **E3 de `trophic_control()`, PR C (seleção de habitat), em 2026-12-20.**
   `dispersal_rule = "habitat_selection"` com `evolution`, `pool_from` e loteria (campo
   médio). Com evolução o emigrante compara as próprias perspectivas (estado genético da
   origem, fenótipo que expressaria no destino, fundo trófico dos residentes do destino;
   `mc_habitat_rates()`), e o fluxo gênico segue os fluxos que se instalaram (kernel efetivo
   por espécie, em todas as opções de `evolution_control()`); com `pool_from`, sítio fechado
   não é destino e quem iria para lá não sai nem paga `disperser_survival`; com loteria quem
   dispersa é a prole antes do recrutamento e a taxa projeta o sorteio deste passo e do
   seguinte (escolha do pacote, sem modelo publicado por trás). `mc_check_habitat()` fica só
   com a exigência de `deterministic = TRUE` (recusa de desenho, que cobre a loteria com
   sorteios). T8 (a–f), T9 (a–e) e T10 (a–d, f) passam na primeira rodada; **T10 (e) falha**:
   com o predador só no sítio 1, a prole das presas se instala no sítio 1 e não no 2 (menos
   prole disputa os microsítios onde há predador: q = 0,2946 contra 0,2857; taxas da presa 1
   de 0,3130 e 0,3045), expectativa ecológica errada, não defeito (motor e conta à mão
   concordam). T1–T6 ficaram idênticos (41 de 42 no total). Desvio para o usuário aceitar:
   em T10 (f) os sítios diferem no ambiente (0,05 e 0,5; r = 1,99 e 2,94 no início), porque
   com evolução o r vem do nicho e não pode ser fixado por sítio. Escolhas que os critérios
   deixaram abertas, a conferir: residentes do passo seguinte na loteria = média de
   sobreviventes e recrutas; `disperser_survival = 1` nos itens "off" (T8 e, T10 c);
   `ne_ratio = 1e30` na opção com `mutation_var`; com `immigrant_selection = TRUE` os
   instalados passam pelo filtro e pagam a sobrevivência; com banco e evolução compara-se o
   estado genético dos ativos. Cobertura fraca: em T8 (e) as opções além de um trait só têm
   critério "desligado" (fluxos reais só em testes unitários de fumaça e uma conta à mão de
   `immigrant_selection`); em T8 (f) só há instalação no passo 1 (empate decidido por
   arredondamento), então a diferença é ausência de fluxo gênico; em T10 (f) o predador não
   persiste. A recusa de `evolution` com `dispersal_lineages()` (2zzx) continua, embora o
   plano dissesse "documentar, não recusar". Implementação do subagente Fable. Falta o
   registro no apêndice e no artigo das funções experimentais (T11), que vem à parte.
2zzzc. **Registro do E3 de `trophic_control()`, em 2026-12-20.** No artigo das funções
   experimentais: seção nova de `trophic_control()` com o E3 cumprido (as três partes, 41 de 42
   critérios, T10 (e) como expectativa ecológica que falhou, sem defeito de implementação; o
   usuário contou o E3 como cumprido), desvios aceitos, recusas de desenho que ficam; linha
   da tabela com E1, E2, E4, E5 e E6 não avaliados; o trecho de `dormancy_control()` sobre os
   limites "not yet" de outras opções passa ao passado. Sem seção no apêndice técnico, que é
   para replicações (E4), como no E3 de `dormancy_control()`. Fica o E3 de
   `dispersal_lineages()`, que esperava este.
2zzzd. **E3 de `dispersal_lineages()`, em 2026-12-20** (pedido do usuário depois de uma
   auditoria só de leitura na `main` 68bf0d52; subagente Fable). Com todas as linhagens na
   mesma propensão, a soma das linhagens já igualava a espécie inteira em quase todas as
   opções do motor; cinco casos rodavam em silêncio e errados, mais um sexto achado ao
   escrever os testes. Um mapa linhagem → espécie vai agora no atributo
   `"dispersal_lineages"` (antes `TRUE`) de `dispersal`, `alpha`, `traits` e `seed_mean`, e
   `mc_dynamics()` o lê uma vez (`lineage_groups()`): (1) `interference` usa a abundância da
   espécie; (2) `extirpation`, `disturbance` com `disturbance_sensitivity` < 1 e
   `bank_disturbance` (o sexto caso) fazem um sorteio por espécie e sítio, e as linhagens de
   uma espécie num sítio se perdem juntas; (3) o `threshold` de `trophic_control()` compara
   a soma da espécie no sítio; (4) novo argumento `seed_mean` em `dispersal_lineages()`, que
   devolve as sementes da espécie divididas pelas linhagens, e o motor para quando há
   linhagens e sementes com outro `seed_mean`; (5) `simulate_evolving_metacommunity()` recusa
   linhagens também sem `evolution`. Resultados sem linhagens inalterados (testes anteriores
   passam; R0 de `replication_mcpeek2024.R` segue em 8,4e-14). Critérios fixados antes
   (5c8789a2), `data-raw/validation_lineages_e3.R`: L1 a L12 passam na primeira rodada
   (determinístico: maior diferença relativa 1,6e-14; sorteios: 51 testes, maior |z| 2,91,
   razões de variância de 0,86 a 1,18 fora os 10 totais degenerados, testados só por |z|
   pela regra fixada antes). Limite pré-existente achado ao desenhar o L4, agora no help:
   com seleção de habitat e loteria, sítios saturados com o mesmo número de microsítios dão
   ao consumidor taxas iguais, e a comparação estrita é decidida pelo arredondamento (com
   50 microsítios em todos os sítios, inteira e dividida diferem em 0,67 e 1,00 aos 200
   passos; o critério usa 40, 50, 60 e 70). Escolhas a conferir: `seed_mean` explícito com
   guarda de erro (e não divisão automática no motor); o desenho da loteria (microsítios
   desiguais, ataque de 0,05 em R-N); a escala de 30 nas rodadas com sorteios; a regra dos
   totais degenerados. Cobertura fraca: A é excluída em A-B-N, e a linha de L9 com 200
   passos em A-B-N já passava antes da correção. O item opcional (função para expandir
   argumentos por espécie) não foi feito: o help diz como expandir à mão. Falta o registro
   no artigo das funções experimentais, que vem à parte.
2zzze. **Registro de E1 a E5 de `dispersal_lineages()`, em 2026-12-21.** No artigo das funções
   experimentais: E1 (help; a frase de `interference` agora confere com o código), E2
   (cobertura de 100%, resultados exatos), E3 (2zzzd, L1–L12), E4 pela replicação de McPeek
   et al. (2024) já registrada no apêndice (R0–R3 passam; R0 inalterado depois do E3), E5
   (Conventions). Começa o E6. Pendente no bloco das experimentais: E1, E2, E4 e E5 de
   `trophic_control()` (o E4 precisa de referência escolhida pelo usuário) e o E6 de todas.
2zzzf. **Segunda auditoria de E1, E2 e E5 de `trophic_control()`, em 2026-12-27.** O artigo
   já dava E1, E2, E4 e E5 por cumpridos em 2026-12-25 (PR #340); esta auditoria refaz a
   conferência equação por equação e não mexe no artigo. **Defeito do motor, corrigido:**
   `trophic_lambda()` e `trophic_lambda_trait()` devolviam a expectativa basal intacta quando
   não restava ligação entre as espécies vivas, de modo que um consumidor com todas as presas
   extintas deixava de pagar a mortalidade e crescia pela taxa de crescimento do seu nicho
   (sem loteria: 10, 20, 40, 80 com r = 2; com loteria ficava constante). Agora decai por
   exp(-m dt), como o help dizia. Resultados registrados que mudam: (i)
   `data-raw/validation_trophic_e3.R`, T1 (b) post hoc: os 12 avisos que as notas não
   mencionavam eram deste defeito (consumidor a 4e19 indivíduos, estouro de inteiro em
   `propagule`), e as "25 sítios com consumidor" eram o defeito; rodado de novo, o consumidor
   se extingue com mortalidade 0,2 e resta em 3 sítios, sem presas, com 0,1; a parte passa
   pela regra fixada, mas não cobre um consumidor que persiste (nota datada no script;
   desenho novo é critério novo, a decidir). (ii) `data-raw/validation_lineages_e3.R`, L6
   (loteria, N de A-B-N) e L7 (a) (N de R-N com perturbação): z e razões mudam, todos os
   critérios seguem passando (nota datada no script). Rodados com a correção e inalterados:
   `validation_trophic_type2`, `replication_livingston2017`, `validation_mcpeek2024`,
   `replication_haegeman2014` (só deSolve); em `livingston_scale` e `livingston_predictive`
   só mudam as inclinações P5, cujo bootstrap não tem semente (não reprodutível, sem relação
   com a correção: o ramo corrigido não foi usado). Não terminaram em 15 minutos com a
   máquina ocupada, sem uso do ramo corrigido até ali: `trophic_validation`,
   `spatial_guariento2026` (e `_d5`), `validation_guariento2026`, `livingston_disturbance`;
   `validation_adaptive_dynamics` usa o ramo só quando o residente se extingue, caso em que
   a aptidão já era NA. Não rodados: `spatial_guariento2026_scale` e
   `replication_mcpeek2024` (4,7 h). **E1:** cada
   equação do help escrita à parte em R e comparada com um passo do motor
   (`tests/testthat/test-trophic-equations.R`): nenhuma equação errada; o help ganhou
   faixas admissíveis, limites (consumidor sem alimento, o que `step_length` escala, o que
   segue aleatório com `deterministic = TRUE`, `threshold` só no modo determinístico) e a
   referência de Holling (1959); os 12 DOIs conferidos no Crossref. **E2:** erros novos para
   nome de espécie vazio, sítios repetidos em `attack` ou `mortality`, `threshold` não
   finito, nome repetido dentro de `trait_attack`; `mc_dynamics()` passa a recusar
   `disp_matrix` com NA, negativos, não numérica ou linha que soma mais de 1 (linha que soma
   menos de 1 continua aceita e está descrita no help: decisão em aberto se deve virar
   erro). **E5:** Conventions ampliada (forma da resposta funcional, passo exponencial,
   competição só entre basais, quem é consumidor, sorteios, ordem dos eventos). **E4:** não
   reavaliado; candidatos e ressalvas no relatório. Pendente: atualizar o texto do artigo
   das experimentais sobre T1 (b) post hoc, e o E6.
2zzzg. **As validações lentas rodadas até o fim com a correção do consumidor sem presas, em
   2026-12-27/28.** Fecha a pendência da 2zzzf (as oito que não tinham terminado ou não
   tinham sido rodadas). Rodadas numa cópia isolada da `main` (ae4639a3, com o #354), só com
   o número de núcleos mudado. **Nenhum critério mudou.** Resultados iguais aos salvos,
   fora data e duração, em sete: `trophic_validation`, `validation_guariento2026` (24 de 24),
   `spatial_guariento2026`, `spatial_guariento2026_d5`, `spatial_guariento2026_scale`,
   `validation_adaptive_dynamics` (as duas rodadas, `identical()`) e
   `replication_mcpeek2024` (R0 a R3). Em `livingston_disturbance`, T0, calibração, resumos
   e critérios iguais; só mudam os quantis do P5, cujo bootstrap em `lp_p5()` não tem
   semente, sem mudar nenhum veredito. Os `.rds` não foram trocados; cada script ganhou uma
   nota datada. Continuam em aberto: semente em `lp_p5()` e o critério novo para T1 (b) com
   um consumidor que persiste com dois atributos.
2zzzh. **API congelada e primeira passada da busca de bugs, em 2026-12-28.** Decidido pelo
   usuário: fechar a 1.0.0 agora e submeter quando o CRAN reabrir (fechado de 2026-12-22 a
   2027-01-07); até lá só entram correções. Antes de congelar, três argumentos foram
   uniformizados, sem depreciação: `ncores` → `cores` (`abc_*()`), `nboot` → `n_boot`
   (`population_shifts()`) e `alpha` → `level` (`wright()`). `lp_p5()` ganhou semente própria;
   os quantis salvos do P5 são de antes dela. Estratégia e achados do piloto em
   `dev/estrategia-bugs.md`: alinhamento de `coords` e `env` por posição em seis funções, erro
   em corrida vazia com `evolution`, argumentos inexistentes ignorados em métodos.
   **Critério novo proposto para T1 (b), a aprovar antes de rodar:** T1 (b'), dois atributos,
   consumidor que persiste. O desenho de T1 com a opção `two_traits`, o consumidor comendo as
   cinco outras espécies com ataque 0,01, eficiência 0,5 e mortalidade 0,2. (i) Cobertura: no
   passo 150, consumidor em 10 ou mais dos 25 sítios junto com ao menos uma presa, e presente em
   todos os passos registrados; sem isso o critério não se avalia. (ii) Com `trait_attack`
   constante em 1, abundância e histórico `identical()` aos da corrida sem `trait_attack`, e
   evolução dentro de `tol_step`. Os valores saíram de uma busca que olhou só a persistência (24
   sítios com consumidor, 21 com presa); a comparação de (ii) não foi calculada.
2zzzi. **Busca de bugs, frentes 1 a 6, em 2026-12-28.** Resultados em
   `dev/estrategia-bugs.md`; scripts em `data-raw/bughunt_*.R`. Corrigidos, com teste: sete
   defeitos silenciosos (seis de alinhamento por posição em vez de nome; espécie inicial sem
   indivíduos dada como viva em `simulate_evolving_metacommunity()`) e os erros internos em
   uso válido. A última passada, com sementes novas, terminou sem A nem B. Nenhuma validação
   precisou ser refeita: as da especiação partem de um só ancestral, que não começa vazio.
   Restam as frentes 7 (ajuda contra código) e 8 (teste dos testes), e os casos C listados lá.
2zzzj. **Taxas de linhagens incipientes e boas, em 2026-12-28 (issue #341, pergunta 32).**
   `incipient_rates()` estima as taxas de iniciação e de extinção por estado, da tabela
   `species` do motor evolutivo. A exposição conta gerações em risco, com a regra de
   `richness_good` (boa na geração g se `completion <= g`), e não o tempo contínuo até
   `completion`, que contaria uma geração incipiente a mais por linhagem completada.
   Decidido pelo usuário: não repetir o que o `treeshapesim` já faz. Por isso a `tree_shape()`
   pedida na issue não foi criada, nem o `treestats` entrou em Suggests: γ e Colless vêm de
   `treeshapesim::tree_shape()` (iguais aos do `treestats` nas árvores do motor, em seis
   corridas) e o β de `treeshapesim::fit_shape()`. Função nova, que não altera
   nenhuma existente: por decisão do usuário, entra na 1.0.0 apesar da API congelada (PR #362).
2zzzk. **T1 (b') de `trophic_control()` cumprido, em 2026-12-28.** O critério de 2zzzh, aprovado
   pelo usuário antes de rodar. Cobertura: consumidor em 24 dos 25 sítios no passo 150, 21 com
   presa, e presente em todos os passos registrados. Com `trait_attack` constante em 1,
   abundância e histórico `identical()` e diferença de evolução 0. Uma configuração, uma
   semente. Os demais resultados de `data-raw/validation_trophic_e3.R` são `identical()` aos da
   quinta corrida; T10 (e) segue falhando, como registrado. (2zzzj é o item do PR #362.)
2zzzl. **Busca de bugs, frentes 7 e 8, em 2026-12-28.** Resultados em `dev/estrategia-bugs.md`.
   Frente 7 (ajuda contra código, três leitores independentes): nenhuma equação errada nos
   caminhos padrão; corrigidos, com teste, argumentos por espécie e por sítio lidos pela posição
   nos três motores, `summary_stats()` com um sítio, `run_scenarios()` com estatísticas fora de
   ordem e erros internos. Frente 8 (mutação, `data-raw/bughunt_mutants.R`): 1.559 trocas em
   `dynamics.R`, `trophic.R` e `evolution.R`; as lacunas reais ganharam teste calculado à mão e
   nenhuma revelou erro. Nenhuma validação foi refeita: a busca em `data-raw/` e nos artigos não
   achou vetor com nomes fora de ordem. Adiado para depois da 1.0.0, por decisão do usuário: se
   `env_cue` com `evolution` deve seguir a média genética da população em vez do ótimo da
   espécie (seção "Depois da 1.0.0").
2zzzm. **Pacote B da ABC, perguntas 2 e 5, em 2026-12-29.** `data-raw/abc_internal.R` e
   `data-raw/abc_visits.R` em tamanho cheio (20 mil simulações, 200 pseudo-observações, o
   desenho de `abc_recovery.R`; critérios no cabeçalho dos scripts desde o PR #339).
   *Pergunta 2, resposta negativa:* as 12 estatísticas da estrutura interna não melhoram a
   recuperação de nenhum parâmetro (critério: R² subir 0,05 ou mais). R² sem e com elas:
   dispersão 0,984 e 0,983, `inter_max` 0,901 e 0,902, `sigma_mean` 0,931 e 0,940, `lambda`
   0,550 e 0,554; cobertura de 0,92 a 0,97 (com 2.000 casos de teste, ver abaixo, o maior ganho
   é de 0,010). A floresta usa algumas (`int_lcbd_cv` é a quarta
   para `sigma_mean`, `int_breadth_occupancy` a terceira para a dispersão), o que sugere que
   repetem a informação das globais (interpretação).
   *Pergunta 5:* com a detecção no modelo, uma visita recupera os cinco parâmetros, e dez quase
   não acrescentam (R² de `sigma_mean` de 0,865 a 0,873, da dispersão de 0,959 a 0,979).
   Ignorando a detecção, `inter_max` e `lambda` seguem recuperáveis com uma visita, a dispersão
   só com cinco (sete com 2.000 casos), e `sigma_mean` com nenhum número até dez: viés de -0,39 a -0,26 da amplitude do
   prior, R² negativo e cobertura de 0,45 a 0,73. Nos casos de detecção baixa (terço inferior
   do prior), dez visitas não bastam para a dispersão (cobertura 0,74). Modelar a detecção rende
   mais que aumentar as visitas.
   *Checagem post hoc com 2.000 casos de teste* (`data-raw/abc_large_test.R`): o R² de `lambda`
   com 200 casos varia de 0,40 a 0,60 conforme o sorteio, em volta do critério de 0,5, e por
   isso `abc_detection.R` (0,45 e 0,48) e este estudo (0,66) discordavam. Com 2.000 casos,
   `lambda` passa por pouco com uma visita: 0,54 (IC 95% de 0,51 a 0,57) com a detecção no
   modelo e 0,53 (0,50 a 0,55) sem ela. Com detecção perfeita, na tabela da pergunta 2, é 0,51
   (0,47 a 0,54): no limite do critério. A dispersão, ignorando a detecção, tem cobertura de
   0,839 com cinco visitas e 0,876 com sete: precisa de sete, não de cinco. O resto não muda.
   Próximos estudos: 2.000 casos ou mais. Os terços de detecção só têm os 200 casos.
   *Conferido:* 300 linhas da tabela de `abc_recovery.rds` (2026-11), refeitas com o motor
   atual, são iguais em 17 de 19 estatísticas; `ses_mpd` e `ses_mntd` diferem em uma linha.
   *Limites:* detecção igual para todas as espécies e sítios, cinco levantamentos no tempo, 25
   sítios, uma árvore e uma paisagem, e o modelo que gerou os dados é o ajustado. O ajuste que
   ignora a detecção usa 50 mil simulações e o outro 20 mil. Extensões, em ordem sugerida:
   detecção variável entre espécies, transferência entre paisagens (pergunta 29) e emigração
   temporária (pergunta 6).
2zzzn. **Estatísticas de modelos auxiliares na ABC (bloco C, xiv), em 2026-12-29.**
   `data-raw/abc_auxiliary.R`: 25, 100 e 400 sítios, 30 espécies, 20 mil simulações e 2.000 casos
   de teste por tamanho, quatro vistas (um ou cinco levantamentos, detecção perfeita ou três
   visitas). Critérios em commit antes do piloto; duas emendas depois dele e antes da rodada, com o
   ok do usuário (sinal filogenético só para `lambda`; `gllvm` como quinto conjunto).
   *C1, queda do erro (1 - R²) de 20% ou mais ao somar as auxiliares às globais.* Faixa entre as
   vistas, com 25, 100 e 400 sítios:
   `sigma_mean` 35 a 45%, 42 a 56% e 39 a 54% (cumprido em todas);
   `log_dispersal` 8 a 37%, 14 a 44% e 16 a 56% (só não com um levantamento e detecção perfeita);
   `inter_max` 9 a 15%, 20 a 26% e 23 a 31% (não com 25; 3 de 4 vistas com 100; todas com 400);
   `lambda` 0 a 1% (nunca; R² de 0,51 a 0,52). Cobertura de 0,90 a 0,99. Em termos absolutos o
   ganho é pequeno, porque o R² já era alto: no máximo 0,08.
   *C2:* os momentos de interação (adaptados de Barbier et al. 2025) vencem os resíduos nas 20
   comparações e o `gllvm` nas duas em que ele entra (25 e 100 sítios). Com competição filogenética,
   resíduos e `gllvm` baixam o erro em 6% no máximo.
   *C3:* de 25 para 100 sítios compensa para `log_dispersal` (4 vistas), `sigma_mean` (3) e
   `inter_max` (2); de 100 para 400, só para `log_dispersal` com um levantamento e detecção
   imperfeita. *C4:* o ganho de `inter_max` vale com competição aleatória (28 a 36%). *C5, gradiente
   não medido:* cumprido por todos os conjuntos (cobertura de 0,88 a 0,93, viés abaixo de 5% da
   amplitude do prior). *C6:* em blocos de 2 × 2 sítios o ganho de `inter_max` cai de 31 para 20%
   (um levantamento) e de 23 para 14% (série).
   *Post hoc:* o C5 não mede se o ganho se mantém. Com o gradiente não medido, o R² de `inter_max`
   cai de cerca de 0,90 para 0,77, e o ganho das auxiliares só se distingue de zero em uma de
   quatro vistas (12%, IC 95% de 7 a 18%; um levantamento, detecção imperfeita).
   *Uso sugerido (interpretação):* auxiliares com 100 sítios ou mais; para competição, os momentos,
   e só com os principais gradientes medidos.
   *Limites:* só `inter_max` teve as famílias separadas, então não se sabe qual gera o ganho em
   `sigma_mean` e `log_dispersal`; o gradiente não medido foi testado só com 100 sítios e para
   `inter_max`; uma árvore e uma paisagem por tamanho; o modelo que gerou os dados é o ajustado; os
   intervalos cobrem o sorteio dos casos de teste, não o das simulações de treino. As tabelas de
   simulações não são versionadas; a semente as refaz.
2zzzo. **Validação da curva de PCPS (`pcps.curve()`), em 2026-12-29: não entra no pacote.**
   `data-raw/validation_pcps_curve.R`: 15 cenários em dois tamanhos (30 e 100 sítios e
   espécies), 1000 réplicas, 199 sorteios de cada nulo, critérios no cabeçalho antes de rodar.
   Nenhum nulo cumpre os seus três critérios com a área entre a curva e a linha 1:1 (pior
   cenário de cada um; limites de 0,07 para erro e especificidade e 0,80 para poder):
   *nulo browniano (Duarte et al. 2018):* erro tipo I de 0,055, poder de 0,143 contra trait sem
   sinal e 0,128 contra sinal alto, e 0,328 de rejeição quando o trait browniano é o filtro;
   *nulo que embaralha pontas (Debastiani & Duarte 2014):* erro de 0,060, poder de 0,181 e 0,196
   de rejeição quando só as distribuições têm sinal. O R² médio por eixo, com o segundo nulo, tem
   erro de 0,065 e poder de 0,916, mas rejeita 0,137 das vezes quando só as distribuições têm
   sinal (100 sítios; 0,057 com 30). Essa estatística entrou nos critérios depois do piloto e
   antes da rodada, com o ok do usuário. Ler a figura pelo envelope eixo a eixo rejeita até 0,40
   (browniano) e 0,65 (pontas) sob H0. Como regra para decidir quando corrigir o CWM pela
   filogenia, a curva sobe o erro em até 0,285 sobre corrigir sempre (limite de 0,02), com ganho
   de poder de 0,21. *Post hoc:* a mesma regra com o R² médio por eixo sobe o erro em 0,026 (30) e
   0,010 (100), com ganho de 0,21 e 0,13; só um estudo novo, com critérios próprios, confirmaria.
   Essa regra usa o nulo de pontas e é nossa: o artigo de 2018 não dá regra operacional. *Post hoc*,
   com o nulo browniano (corrigir se a curva fica dentro do envelope), o erro sobe até 0,275.
   *Conferido:* curva igual à do PCPS 1.0.9 em 12 comunidades (1e-14). *Achado à parte:* os
   resíduos normalizados do PGLS (correção de 2018) dependem da ordem das pontas na árvore.
   *Limites:* os Data S1 e S2 do artigo de 2018 não foram lidos; não houve comparação com um teste
   direto do sinal do trait (K). Resultado no artigo `whole-tree`.
2zzzp. **Detecção com sinal filogenético e agrupamento espúrio (pergunta 4), em 2026-12-29/30.**
   `data-raw/detection_phylo_signal.R`: 6 mil comunidades (25 sítios e 30 espécies ou 100 e 60;
   neutras, com filtragem ou com competição), 24 levantamentos em cada uma, critérios no cabeçalho
   antes de rodar. A mesma comunidade é analisada como é e como foi registrada. Só a rejeição de
   MPD e MNTD na metacomunidade; nominal de 0,05. Os números abaixo são da comunidade grande.
   *C0 e C1:* cumpridos. Sem sinal na detectabilidade, a rejeição fica em no máximo 0,068, mesmo
   com 53% das ocorrências registradas.
   *C2, principal:* **não cumprido** (pedia 0,10 ou mais em 3 dos 6 esforços). Com sinal, a
   rejeição do MPD no nulo de espécies registradas é de 0,227, 0,137 e 0,087 (p 0,05 por
   indivíduo; 1, 3 e 10 visitas) e 0,089, 0,072 e 0,059 (p 0,20); a do MNTD vai de 0,167 a 0,051.
   Com o nulo do pool regional, o terceiro esforço fica em 0,099, no limite. Há agrupamento
   espúrio, portanto, só com pouco esforço.
   *C3:* não cumprido: o desvio do SES é de no máximo 17% do efeito da filtragem (limite de 25%).
   *C4:* com p 0,05, nem 10 visitas bastam para o MPD; com p 0,20, 3 (pool regional) ou 10.
   *C5:* embaralhar só dentro de classes de cerca de 6 espécies de ocorrência registrada parecida
   (`strata`) resolve: rejeição de 0,044 a 0,060 e poder contra filtragem de 0,88 ou mais. O nulo
   de `swap` não: rejeita 0,26 (MPD) e 0,28 (MNTD) já nas comunidades verdadeiras.
   *C6:* não cumprido: a detecção não esconde a sobredispersão (de 0,933 para 0,839 no pior caso).
   *C7:* `pcps_test()` (até 0,052) e `node_test()` (0,026, uma só célula) não erram.
   *Sem critério:* na comunidade pequena o efeito é menor (até 0,091 no MPD), mas o poder contra
   competição cai de 0,565 para 0,433 com o menor esforço, em que 178 de 1000 réplicas não têm
   espécies para o teste. O teste t do SES entre sítios rejeita 0,62 (grande) e 0,34 (pequena) das
   comunidades neutras verdadeiras, sem erro de detecção; a causa é a dependência
   entre sítios que compartilham espécies (2zzzq).
   *Limites:* uma intensidade de variação da detectabilidade (dp 1,5), uma dispersão, árvores de
   Yule, detecção igual entre sítios; dispersão, largura de nicho e competição foram calibradas nas
   comunidades verdadeiras antes dos critérios. O nulo `strata`
   não é novo (busca de 2026-12-30, depois da rodada): é uma variante do modelo 1a de Hardy (2008,
   10.1111/j.1365-2745.2008.01421.x, texto completo lido), que permuta espécies de abundância
   parecida, ou de frequência de ocorrência parecida se o dado é de presença, e que ele recomenda
   quando a abundância tem sinal filogenético. Lososová et al. (2015, 10.1111/jvs.12308) o usaram
   com frequência de ocorrência. Hardy define as classes pela razão máximo/mínimo (3 nas
   simulações, 4 no exemplo) e aconselha mudar os limites a cada permutação; aqui são cerca de 6
   espécies por classe. *Ressalva:* para o MPD médio entre sítios, o 1a não foi exato em Hardy
   (tabela 4, 1000 réplicas): rejeita 0 com abundância sem sinal e 0,130 e 0,133 com abundância
   agrupada, contra 0,996 e 0,997 do nulo de pontas. O bom resultado do `strata` aqui (0,044 a
   0,060) vale para os nossos cenários. Hardy não trata de detecção, e não achamos uso contra
   detecção com sinal.
   As réplicas não são versionadas; a semente as refaz.
2zzzq. **Teste t do SES entre sítios: causa e precedentes, em 2026-12-30 (post hoc).**
   `data-raw/ses_across_sites.R`, sem critérios prévios: 1000 comunidades neutras por tamanho, com
   as espécies embaralhadas nas pontas, de modo que a hipótese nula vale por construção. O teste t
   do SES do MPD rejeita 0,596 (98 sítios) e 0,314 (23) quando o embaralhamento é o mesmo para
   todos os sítios, e 0,053 e 0,060 quando cada sítio tem o seu. A correlação média do SES entre
   sítios é de só 0,11 e 0,10. Comparar a média observada com as médias dos embaralhamentos
   conjuntos dá 0,049 e 0,044. Logo, a inflação vem da dependência entre sítios.
   *Precedente principal, lido no texto completo:* Hardy (2008, 10.1111/j.1365-2745.2008.01421.x)
   já alerta que a independência estatística entre amostras precisa ser avaliada e mostra o mesmo
   tipo de erro no MPD médio entre sítios. Com 100 sítios e abundância sem sinal, o nulo que
   sorteia as espécies em cada sítio de forma independente (2s) rejeita 0,721 (0,362 agrupamento
   mais 0,359 sobredispersão), e o que embaralha a árvore uma vez para todos (1s), 0,039 (tabela
   4). Ele atribui o erro à variância subestimada da média. Para um sítio só, o 2s é satisfatório
   sem sinal forte na abundância. Ele não usa teste t nem SES; a média observada é comparada com
   as médias aleatorizadas, como na alternativa acima.
   *Outros (OpenAlex, Consensus, Scholar Gateway e Undermind):* não achamos a demonstração para o
   teste t do SES. Miller, Farine & Trisos (2017, 10.1111/ecog.02070) usaram Wilcoxon do SES entre
   parcelas e acharam cerca de 22% de erro tipo I com o nulo de pontas (1s) nas métricas alfa,
   contra cerca de 5% nas beta, que têm um só valor por metacomunidade; atribuem o erro ao nulo.
   Interpretação nossa: boa parte vem do teste entre parcelas. O mecanismo é conhecido em CWM e
   regressões: Hawkins et al. (2017, 10.1111/jbi.12953), Zelený (2018, 10.1111/jvs.12688), Miller,
   Damschen & Ives (2019, 10.1111/2041-210X.13119) e Tsang & Cadotte (2025, 10.1111/ele.70267).
   No manuscrito, apresentar como extensão ao teste t do SES do que Hardy (2008) mostrou para a
   média do MPD, sem alegar novidade do mecanismo.
   *Limites:* só MPD, comunidades neutras e nulo de pontas. De Miller et al. (2017) e Tsang &
   Cadotte foram lidos trechos do texto; dos outros, o resumo ou a leitura feita pelo Undermind.
2zzzr. **DAMOCLES com especiação endógena (pergunta 23), em 2026-12-30: não recupera as taxas.**
   `data-raw/q23_evolving_rates.R`, com desenho e critérios no commit dd0fec26, antes da rodada:
   17 células (7 cenários, até 3 níveis de turnover), 200 metacomunidades por célula, 30 sítios, 500
   gerações, árvores de 30 a 250 espécies. Ajuste principal com 10 sítios e taxas compartilhadas;
   3400 réplicas, nenhum erro, todos os ajustes convergidos.
   *Critérios.* Q0: o controle (`simulate_damocles()` na mesma árvore, com as taxas verdadeiras)
   é informativo para γ em 15 células e para μ em 10. Q1, recuperar cada taxa: γ em 3 de 15, μ em
   0 de 10 (exigido 80%). Q2, recuperar γ/(γ+μ): 2 de 17 (exigido 80%). Q3, correlação de Spearman
   entre estimado e verdadeiro: 0,55 (γ) e 0,41 (μ), exigido 0,8. Q4, cobertura do IC de 95% de ao
   menos 90% com dez sítios, onde o controle a alcança: nunca para γ; para μ em 4 células, nas
   quais a estimativa mediana é praticamente zero. Q5, `damocles_test()` num sítio, sem competição
   nem nicho: passa, com rejeição de no máximo 0,055. Resposta pela regra fixada: "não".
   *Direção.* Em geral as duas taxas saem subestimadas: em `base`, a mediana de estimado/verdadeiro
   vai de 0,50 (turnover rápido) a 0,82 (lento) para γ, e de 0,28 a praticamente zero para μ.
   `point` lento e `full` superestimam as duas; a causa não foi investigada. Outras definições da
   taxa verdadeira (linhagens extintas, perdas ocultas, sem populações efêmeras) não mudam a
   conclusão.
   *Causa (post hoc, `data-raw/q23_causes.R`, 60 réplicas em 6 células).* Processo de dois estados
   nas mesmas árvores, com uma violação por vez. Em `base` médio, a mediana de estimado/verdadeiro
   (γ; μ) é 1,03; 1,00 com taxas constantes, 0,99; 0,99 se a linhagem nunca perde o último sítio,
   0,64; 0,07 quando a colonização é proporcional à ocupação, e 0,64; 0,06 com extinção dependente
   da idade da população; na metacomunidade, 0,65; 0,10. Logo, a colonização que cresce com o
   número de sítios ocupados basta para o viés em `base`; o modelo supõe a mesma γ para todas as
   espécies, e ali as que ocupam 23 a 30 sítios colonizam cerca de 12 vezes mais que as de até 3.
   Com competição, explica só parte (γ 0,53 contra 0,25).
   *Limites:* colonizadores só da própria metacomunidade (um pool externo grande e constante não foi
   testado); árvores pequenas foram rejeitadas, o que seleciona réplicas; os limiares são escolha
   nossa. O teste rejeita no máximo 0,051 com competição ou nicho isolados e 0,158 em `full`, mas foi
   aplicado a um sítio por réplica, e isso não mede o poder com vários sítios.
   As réplicas não são versionadas; a semente as refaz.
2zzzs. **Coexistência com evolução (pergunta 10), em 2026-12-30: a evolução desestabiliza.**
   `data-raw/q10_coexistence_evolution.R`, com desenho e critérios no commit af3f3d6f e as emendas
   de validade registradas no cabeçalho, feitas depois de um piloto do qual só se leram as checagens
   de validade; análise em `data-raw/q10_analysis.R`, escrita antes dos resultados. 48 células
   (dispersão 0,001, 0,01 ou 0,1; paisagem implícita ou grade; ambiente constante ou flutuante;
   `r_max` igual ou desigual; competição inter/intra 1 ou 0,5), 50 comunidades por célula, 25 sítios,
   6 espécies, h² de 0, 0,1 ou 0,5 com a mesma variância fenotípica. Medida: taxa de crescimento de
   cada espécie quando rara, com invasor e residentes já adaptados aos residentes (Yamamichi, Gibbs
   & Levine 2022), decomposta por `coexistence_mechanisms(scale = "spatial")`. 2400 comunidades,
   nenhum erro.
   *Validade.* 47 de 48 células; a excluída (dispersão 0,001, grade, flutuante, `r_max` desigual,
   competição 1) teve residentes em equilíbrio em 94% das comunidades, contra 95% exigidos.
   *Critérios* (94 casos: 47 células × 2 valores de h²). C1, taxa média de invasão: cai em 94,
   "desestabiliza". C2, desvio-padrão entre espécies: cai em 89, "iguala". C3, menor taxa: cai em 94,
   "prejudica"; todas as espécies invadem: cai em 40, "depende". C4: a covariância entre fitness e
   densidade é o componente que mais muda nos 94.
   *O que decide o "depende" é a competição.* Com 0,5, a taxa média cai de 0,92 para 0,42 (h² 0,5),
   mas todas invadem em 99,5% das comunidades (98,5% sem evolução). Com 1, cai de 0,73 para 0,02,
   todas invadem em 9% (88% sem evolução) e persistem 4,99 de 6 espécies (5,86 sem evolução).
   *De quem é o efeito (C5).* Da evolução dos residentes (−0,47 a −0,78 na taxa média); a do invasor
   compensa pouco (+0,11 a +0,15). Interpretação nossa: monopolização, os residentes adaptados a
   todos os sítios tiram do invasor os sítios em que ele cresceria melhor. Coerente com isso (C6),
   com competição 1 e evolução, 3% a 13% das espécies persistem quando chegam juntas e não invadem
   quando raras.
   *Conferência (post hoc, `data-raw/q10_checks.R`).* A taxa média cai em mais de 99% das
   comunidades; dar ao invasor 1200 passos para se adaptar, em vez de 200, muda a taxa em no máximo
   0,015 (18 comunidades).
   *Limites:* "iguala" vale em termos absolutos: com competição 1, o desvio-padrão cai de 0,38 para
   0,09, menos que a taxa média, e a desigualdade relativa aumenta. A competição não depende dos
   traits, então a evolução não pode criar diferença de nicho por deslocamento de caracteres, e isso
   favorece a resposta; ela vale para a adaptação ao ambiente. Variância genética constante, sem
   deriva; os limiares são escolha nossa. As comunidades não são versionadas; a semente as refaz.
2zzzt. **Coexistência com evolução, duas extensões da pergunta 10, em 2026-12-30: a evolução segue
   desestabilizando.** `data-raw/q10b_run.R`, com desenho, critérios e literatura no cabeçalho,
   no commit fa6b51fd, antes de qualquer rodada; a emenda (a), de validade, saiu depois de um piloto
   do qual só se leram validade e custo. Motor próprio (`q10b_engine.R`, com versão em C++ conferida
   contra ele), validado contra o do pacote (`q10b_validation.R`, E1 a E5 passam) e contra as
   taxas da pergunta 10 (`q10b_against_q10.R`: 300 taxas, diferença máxima 0,0085). Análise em
   `q10b_analysis.R`, conferência post hoc em `q10b_checks.R`. 24 células × 50 comunidades por
   etapa, só paisagem implícita, nenhum erro; 423 de 432 e 604 de 624 combinações válidas. Incluir
   as inválidas não muda a resposta principal.
   *Etapa 1, competição que depende dos traits e os seleciona.* D1, taxa média de invasão com
   evolução: cai em 46 de 46 casos (ω = 20; 0,88 para 0,29), 47 de 47 (ω = 10; 0,96 para 0,30) e 48
   de 48 (ω = 5; 1,05 para 0,39): "desestabiliza". Todas invadem: "depende". D2: a seleção por
   competição atenua sem reverter; com ω = 5 e competição 1, todas invadem em 73% das comunidades,
   contra 42% só com o kernel e 98% sem evolução. D3 não cumprido: a ordem prevista entre as
   larguras não apareceu em nenhum de 47 casos. **D4 não cumprido:** a distância entre as
   espécies do sítio aumentou em 21 de 46 casos (ω = 10) e 26 de 46 (ω = 5), abaixo dos 80%; pelo
   critério, D1 não é um teste limpo de deslocamento de caracteres. Post hoc: onde as seis espécies
   persistem nos dois cenários, a distância média aumenta em todas as combinações, então a falha
   parece vir da perda de espécies com competição 1. D5 não cumprido: o ponto de partida do invasor
   muda a taxa em cerca de um terço dos casos, quase sempre para cima.
   *Etapa 2, deriva e variância genética dinâmica.* E1, com Ne/N de 0,1 e variância dinâmica: a taxa
   média cai em 47 de 47 casos (0,82 para 0,41); a resposta da pergunta 10 se mantém. E5, com
   ω = 10: cai em 48 de 48 (0,95 para 0,47). E2 não cumprido: a deriva só atenua o efeito com pouca
   mutação (20 de 24 casos com Vm de 0,01), e quase nada muda com variância constante. E3 não
   cumprido: a variância dinâmica atenua em 27 de 46 casos (ω infinito) e 30 de 46 (ω = 10). E4 ao
   contrário do previsto: o invasor de 10 indivíduos perde igual ou mais que o de 1000, nunca menos.
   Descritivo, sem critério prévio: com h² de 0,5, sem kernel e competição 1, as espécies que
   persistem e não invadem quando raras passam de 5% para 29% com deriva.
   *Limites:* abundância determinística, então o invasor raro não morre por acaso; traits normais em
   cada população, sem ramificação; um só trait para o ambiente e a competição; competição
   simétrica. As comunidades não são versionadas; a semente as refaz.
2zzzu. **Monopolização no espaço e no tempo (pacote A: perguntas 16, 13, 30 e 7), em 2026-12-30.**
   `data-raw/mono_run.R`, com desenho, literatura, critérios e emendas em
   `dev/plano-pacote-monopolizacao.md`, commitados antes da rodada completa. Análise em
   `mono_analysis.R`, conferência post hoc em `mono_checks.R`. Cinco estudos, nenhum erro. M é a
   fração de sítios em que a espécie de melhor ótimo original está ausente, não invade, e invadiria se
   os residentes não tivessem evoluído; um efeito conta se passa de 0,05 e o IC 95% exclui 0.
   *Validade: tudo passa.* V1, invasão simulada: concordância de 0,967. V2, M sem evolução: no
   máximo 0,027. V3, dos passos 1000 a 3000: 0,009 e 0,029. Controle implícito da 16: 0,023. V4: M
   é menor com 100 sítios (0,29 contra 0,39, com h² de 0,1), então vale para contrastes, não como
   valor absoluto.
   *16, cabeceiras: "depende" (H16a em 2 de 6 células).* +0,07 com dispersão de 0,01; +0,02 a
   +0,04 com 0,001 e 0,1. H16b (gradiente longitudinal) e H16d (dispersão por terra): nenhuma
   mudança chega a 0,05. H16c depende da dispersão: a deriva para jusante soma 0,11 com 0,1, nada
   detectável com 0,01, e tira 0,04 a 0,07 com 0,001. Mais imigrantes, menos M, em todas as células.
   **Alcance, corrigido em 2zzzx:** o sinal da 16 e o efeito dos imigrantes valem para este desenho, com
   10 espécies e competição igual entre e dentro das espécies. Com 100 espécies e competição menor
   entre elas, os dois se invertem.
   *13, dormência: H13a cumprida.* Sob mudança direcional o banco reduz M em 10 de 16 células; na
   mais forte, de 0,55 para 0,06. Quase tudo é a evolução mais lenta: o controle sem banco, com a
   evolução igualmente desacelerada, cai para 0,10. **H13b e H13c não cumpridas, com sinal
   contrário:** o banco reduz M em 5 de 8 células sob flutuação e em 2 de 8 em ambiente constante,
   contra Wisnoski et al. (2019) e Lin et al. (2024, preprint). H13d não cumprida: o efeito próprio
   do banco passa de 0,05 em 5 de 32 células, **sempre para cima** (+0,07 a +0,09, com germinação de
   0,2; quatro delas com h² de 0,1 e ambiente constante ou flutuante). Interpretação nossa: o banco
   favorece um pouco a monopolização, e o tempo de geração mais longo pesa mais.
   *30, extinção de manchas: H30a não cumprida.* M fica estável até 0,0003 a 0,001 por sítio e passo e
   depois cai; não há máximo intermediário. H30b cumprida: M fica abaixo de 0,08 nos 100 primeiros
   passos depois da extinção, sobe e satura mais cedo com h² de 0,5. H30c não cumprida: agrupar as
   extinções não muda M em 0,05.
   *7, rastro: H7a cumprida, H7c não.* AUC de 0,95 só com composição, 0,98 com o ambiente e com o
   trait médio da espécie, 1,00 com o trait por população. O salto previsto não aparece porque a
   composição já basta. H7b: o R² de M vai de 0,62 a 0,88. Post hoc, porque 1,00 é bom demais: só com
   medidas de trait que não dependem da escala do ambiente, o AUC contra plasticidade cai para 0,87
   (0,60 só com a correlação trait-ambiente), mas volta a 0,997 com a composição junto. O
   classificador reconhece **que houve evolução**, não a monopolização em si.
   *Limites:* na 7 o ambiente é medido sem erro, em todos os sítios e com 10 indivíduos por
   população, e os modelos vêm do mesmo simulador; o AUC é teto, não o que se espera no campo. 105 das
   10000 comunidades, 102 delas do modelo plástico, saíram por ter menos de 20 sítios ou de 3
   espécies. Variância genética constante; competição igual entre espécies e independente do trait.
   A comparação empírica da 7 está em 2zzzv, e a da 16 em 2zzzw. As comunidades não são versionadas; a
   semente as refaz.
2zzzv. **Comparação empírica da pergunta 7: evolução ou plasticidade em dois conjuntos de campo, em
   2026-12-30 e 31.** Critérios e cinco emendas em `dev/criterios-comparacao-empirica.md`, cada portão
   commitado antes de abrir o dado seguinte. Seis modelos simulados com o desenho de cada conjunto,
   12000 comunidades cada, 13 medidas sem unidade e random forest; scripts `data-raw/mono_empirical_*.R`.
   "Evolução" exige P >= 0,90 contra os seis modelos e contra a plasticidade, e > 0,5 só com o trait.
   *Portões: todos passam nos dois.* AUC contra plasticidade de 0,95 (Brans) e 0,97 (tundra); só com o
   trait, 0,77 e 0,85. Nenhuma de 500 comunidades com plasticidade diferente entre espécies recebeu
   "evolução".
   *Cladóceros urbanos (Brans et al. 2017), teste do método: não resolvido.* P(evolução) de 0,53; 0,70
   contra plasticidade; 0,73 só com o trait; igual em 9 de 9 repetições. A correlação entre tamanho e
   urbanização dentro das espécies é de 0,03, e a urbanização explica 1% da composição. A concordância
   com os autores, que atribuem a mudança sobretudo a causas não genéticas, é fraca: não resolver não é
   acertar.
   *Tundra (Abrego et al. 2025), SLA: variação intraespecífica adaptativa, origem não resolvida, e
   sensível.* 0,94; 0,84 contra plasticidade; 0,81 só com o trait. O 0,94 passa das 200 permutações, e
   os três modelos sem variação dentro das espécies não reproduzem os dados. O veredito vale em 6 de 12
   repetições (o critério pedia 75%): quatro gradientes sozinhos (radiação, neve, umidade, graus-dia)
   dão "não resolvido"; tirar a variância dentro das espécies, ou usar altura (110 espécies, fora do
   desenho simulado), dá "evolução".
   *A inclinação para evolução contra plasticidade vem da composição, não do trait.* Com o trait
   embaralhado a mediana é de 0,68 em Brans e 0,87 na tundra, perto ou acima do observado.
   *Limites:* mesmo quando a evolução é verdadeira, só 28% a 36% das comunidades simuladas com o desenho
   da tundra recebem "evolução"; AUC alto não garante veredito. M é quase nulo neste desenho (média de
   0,02 a 0,03), então nada aqui trata de monopolização, e M não foi previsto. Um só gradiente, paisagem
   implícita. Só jardim comum, transplante ou dados genéticos separam as duas origens. Dados de campo e
   comunidades simuladas não são versionados.
2zzzw. **Comparação empírica da pergunta 16: riachos de cabeceira, em 2026-12-31.** Critérios e quatro
   emendas em `dev/criterios-riachos-pergunta-16.md`; os portões foram commitados antes de abrir cada
   composição. Scripts `data-raw/stream_*.R` e `data-raw/tributary_*`. Medida: desajuste entre o sítio
   e os centros de nicho das espécies, calculados sem ele. Seis modelos simulados com o desenho de cada
   conjunto (999 e 600 jobs), mais um controle sem efeito de posição.
   *Sem padrão nos dois.* Green et al. (2022), 79 riachos em 4 redes: T = -0,16 (p = 0,19 no controle e
   0,24 nas rotações). Milesi & Melo (2026), 9 pares de tributários de mesmo porte: D = -0,60
   (p = 0,086 no controle e 0,090 nas trocas de sinal), na direção do efeito de massa, mas dependente
   do gradiente (-0,07 sem as variáveis de tamanho; +0,31 no segundo eixo).
   *Sem atribuição a evolução.* B1 falha nos dois, com sinal contrário a H16a: com evolução, M é menor na
   cabeceira (-0,019 e -0,020). B2 falha em Green (AUC de 0,63 e 0,62) e passa em Milesi & Melo (0,73 e
   0,71). B4: nenhum modelo reproduz Green; quatro reproduzem Milesi & Melo, mas nenhum dá a riqueza
   menor e o aninhamento publicados para as cabeceiras.
   *Não combina com 2zzzu,* em que a cabeceira tinha M maior com dispersão intermediária (+0,07) e mais
   imigrantes davam menos M. **Resolvido em 2zzzx:** a inversão vem do pool maior junto com a competição
   menor entre espécies, não das redes reais.
   *Limites:* poder baixo (o teste detecta cerca de 2% por lado nas simulações com evolução), então a
   ausência de padrão não é evidência contra H16a. Em Milesi & Melo o esperado sem efeito é D = -0,28, não
   zero, e as trocas de sinal testam zero. A ordem das bacias na tabela foi inferida pelas altitudes; só
   afeta as simulações. Coordenadas e drenagem foram cedidas por A. S. Melo e não são versionadas.
2zzzx. **O sinal da cabeceira: por que 2zzzu e 2zzzw discordam, em 2026-12-31.** Critérios em
   `dev/criterios-sinal-cabeceira.md`, commitados depois de pilotos com sementes próprias e antes da
   rodada completa. `data-raw/headwater_sign.R` e `headwater_sign_analysis.R`: 96 células (rede,
   ambiente, pool, competição, dispersão), 112 comunidades cada, sem falhas. dM é M na cabeceira menos M
   no grupo de comparação.
   *Portão P1: passa.* dM vai de +0,066 (IC 95%: 0,044 a 0,088) no canto de 2zzzu a -0,061 (-0,070 a
   -0,052) em Green e -0,053 (-0,071 a -0,033) em Milesi & Melo.
   *Veredito: combinação.* Parte da diferença (Shapley), em Green e em Milesi & Melo: competição de 1
   para 0,8, 64% e 45%; pool de 10 para 100 espécies, 39% e 39%; ambiente de campo, 11% e 11%; rede com a sua
   definição de cabeceira, -14% (sentido contrário) e 6% (IC inclui zero). Nenhum fator chega à metade
   nas duas redes.
   *Hipóteses.* S1 (competição 1 é um caso especial), sim: na rede ideal, dM de +0,042 com 1, -0,003 com
   0,95, -0,018 com 0,8 e -0,005 com 0,6. S2 (pool), sim. S3 (ambiente), em parte: contribui pouco, e em
   Green some na média de todas as células. S4 (rede), não: a própria rede ideal inverte o sinal.
   *Post hoc, a escada separada por pool.* Na rede ideal, com 10 espécies, +0,063, +0,014, +0,004 e
   +0,003; com 100, +0,022, -0,019, -0,040 e -0,013. A inversão exige os dois fatores. A inclinação de M
   contra o log dos imigrantes acompanha: negativa no desenho de 2zzzu, positiva com 100 espécies e
   competição menor que 1. Como a cabeceira recebe menos imigrantes, dM muda junto.
   *Limites:* as hipóteses foram escritas depois dos pilotos. O sinal negativo é forte com dispersão de
   0,1 (-0,12 e -0,10 nos cantos de campo) e quase nulo com 0,01 (-0,003, IC inclui zero, e -0,007).
   Rede e definição de cabeceira só se separam na rede ideal. O desenho mostra quando o efeito dos
   imigrantes se inverte, não por quê. As comunidades não são versionadas; a semente as refaz.
2zzzy. **Por que o efeito dos imigrantes sobre M muda de sinal, e a diluição genética, em 2027-01-01.**
   Critérios em `dev/criterios-mecanismo-monopolizacao.md` e `dev/criterios-diluicao-genetica.md`,
   commitados depois de pilotos com sementes próprias e antes das rodadas completas. Fluxo comentado, com o
   gráfico-resumo, em `dev/analise-mecanismo-monopolizacao.qmd`. Scripts
   `data-raw/monopolization_mechanism.R` e `genetic_dilution.R`, cada um com o seu `_analysis.R`; 224
   réplicas, sem falhas.
   *Mecanismo.* M é o produto de três etapas: a melhor espécie está ausente (chegada), não cresce entre os
   residentes (bloqueio) e cresceria se eles tivessem os ótimos originais (fundadores). Diferença de M entre
   os sítios com mais e com menos imigrantes, no rio ideal: -0,071 (IC 95%: -0,084 a -0,058) com pool de 10 e
   competição 1, e +0,015 (0,012 a 0,018) com pool de 100 e competição menor que 1. O sinal se inverte nas
   quatro redes (rio, plano, Green e Milesi & Melo). Sem evolução, M de no máximo 0,001.
   *H1, muda a etapa limitante: sim.* A chegada explica 95% a 98% da queda, e o bloqueio 96% a 106% da subida,
   nas quatro redes. *H0, empacotamento (mais espécies residentes bloqueiam mais): em parte.* Responde por
   63% do efeito sobre o bloqueio no rio e 64% no plano, mas 44% em Green e 27% em Milesi & Melo. *H2, sim:*
   mais imigrantes aumentam o peso dos residentes também onde M cai. *H4, sim:* com pool de 100 e competição
   1, M cai (-0,027) pela etapa dos fundadores.
   *H3, diluição genética: sim.* Nas ilhas, com o mesmo total de imigrantes, log(L - 1) sobe 0,57 (0,56 a
   0,59) de 1 para 16 espécies com evolução, e -0,004 (IC inclui zero) sem ela.
   *Por que há diluição.* O fluxo gênico só ocorre dentro da espécie, então a carga depende dos imigrantes
   sobre os residentes da mesma espécie. D1, sim: a curva de ilhas com uma espécie prevê a defasagem nas
   ilhas com várias, sem ajuste (R2 de 0,993 a 0,998, viés de até 0,004). D2 e D3, sim: a defasagem da
   espécie dominante cai 0,68 de 1 para 16 espécies com o total fixo, e sobe 0,57 com o número por espécie
   fixo. D4, sim: o ganho exige dominância; a dominante fica 0,55 abaixo do que daria uma divisão por
   igual, e as outras 0,29 acima. D5, sim: a diversidade das outras não age por si.
   *Precedentes (busca de 2027-01-01).* Nenhum achado que fixe o total e varie o número de espécies. D3
   concorda com Yamaguchi et al. (2021, doi:10.1098/rspb.2021.0255), que fixam os imigrantes por espécie.
   *Limites:* só H0 veio antes dos pilotos. D1 é quase consequência das premissas (G constante, competição que
   não depende do trait), e usa 21% das populações, as de 20 ou mais indivíduos. Por isso a explicação de
   Alzate et al. (2017, doi:10.1111/jeb.13123), competição que seleciona contra imigrantes, não pode surgir
   aqui. Nas redes ideais a subida de M é pequena. As comunidades não são versionadas; a semente as refaz, mas as de
   Green e de Milesi & Melo exigem os dados de campo.
2zzzz. **Teoria da diluição genética, em 2027-01-01. Exploratório: sem critérios commitados antes.**
   *Mudança de lugar (2027-01-01):* a teoria, as extensões, o mapa e a robustez (2zzzz a 2zzzzc) seguem num repositório próprio,
   `genetic-dilution`, privado até a publicação. Os arquivos citados nas quatro entradas estão no histórico público, no commit
   a050c7fa. Ficou aqui o primeiro experimento (`genetic_dilution.R`), que `dev/analise-mecanismo-monopolizacao.qmd` usa.
   Derivação em `dev/teoria-diluicao-genetica.qmd`; `data-raw/genetic_dilution_theory.R` a compara com simulações, sem
   parâmetro ajustado. Com G constante, a defasagem é m / (m + s(1 - m)), com m os imigrantes sobre os residentes da
   mesma espécie e s = G / V. *Dividir por igual não muda a carga* entre espécies idênticas, com competição 1. *A
   dominância surge sozinha* quando D^2 x(1 - x)(1 - x + sx) > G, com D a distância ambiental às fontes e x a defasagem:
   só é possível com D^2 acima de cerca de 27G / 4. Com G = 6, D = 6,28; nas simulações, a fração da mais abundante de
   4 espécies vai de 0,55 (D = 6) a 0,82 (D = 8). *R2 das previsões:* 0,99995 com uma espécie; 0,992, 0,945 e 0,846 com
   várias e competição 1, 0,8 e 0,5. *G dinâmica, motor individual: a diluição continua.* Com D = 15 e 64 imigrantes ao todo,
   a defasagem da dominante é 0,28, 0,09 e 0,03 com 1, 4 e 16 espécies. Seguir a distribuição inteira dos valores
   genéticos explica 0,981; supor G constante, 0,403.
   *Correção a 2zzzy:* os níveis de imigração de `genetic_dilution.R` estão 11% acima do rótulo (6,4 é 7,1), porque os
   emigrantes saem antes da perda por dispersão. Vale igual para a referência e os tratamentos; D1 a D5 não mudam.
   As premissas que faltavam foram relaxadas em 2zzzza.
2zzzza. **Extensões da teoria da diluição genética, em 2027-01-01. Com critérios commitados antes de cada rodada.**
   `data-raw/genetic_dilution_extensions.R` e `_analysis.R`; resultados no mesmo `dev/teoria-diluicao-genetica.qmd`. Os
   critérios saíram de pilotos com outras sementes: a rodada confirma o piloto, não é teste às cegas. *Primeira rodada
   (`dev/criterios-diluicao-extensoes.md`): 5 de 6.*
   E1, sim: se a competição cai com a diferença de trait (largura w), o limiar previsto da dominância desce de D = 6,3
   para 3,0 (w = 9). E2, sim: com total de imigrantes fixo, a diluição continua. *E3, não:* com imigrantes por espécie
   fixos, mais espécies deveriam passar a ajudar a dominante nos dois motores; no de população o IC incluiu zero.
   E4, sim: com competição menor que 1, vários números de espécies adaptadas são estáveis, e a recursão prevê a
   defasagem de cada um (R2 0,98). E5, sim: a deriva ecológica suaviza o limiar (erro máximo de 0,01). E6, sim: com G
   perdida por deriva e reposta por mutação, dividir os imigrantes piora a adaptação abaixo do limiar, em relação a G
   constante; acima, a diluição continua.
   *Inversão de sinal, rodada própria (`dev/criterios-diluicao-inversao.md`): 3 de 3.* E3 falhou porque os motores
   partiam de inícios diferentes. Com a dominante já adaptada nos dois e w = 10, a defasagem cai de 1 para 8 espécies
   (0,020 no de população, 0,097 no de indivíduos); se a competição não depende do trait, sobe. Com 16 espécies e G = 6
   o motor de população colapsa; com G = 14, a que surge nos indivíduos porque os imigrantes trazem variância, não.
   *Precedentes:* busca em quatro bases, nenhum dos dois resultados centrais na forma completa. Próximos: Yamaguchi et
   al. 2021 (10.1098/rspb.2021.0255), Case e Taper 2000 (10.1086/303351), Tufto 2001 (10.1086/321987), lidos só no
   resumo.
   Os precedentes lidos na íntegra, o mapa da inversão e os outros formatos de competição estão em 2zzzzb.
2zzzzb. **Mapa da inversão de sinal na diluição genética, em 2027-01-01. Com critérios commitados antes da rodada: 5 de 5.**
   `data-raw/genetic_dilution_map.R` e `_analysis.R`, `dev/criterios-diluicao-mapa.md`; resultados em
   `dev/teoria-diluicao-genetica.qmd`. Os critérios saíram de um piloto com outras sementes. Com imigrantes por espécie fixos, mais espécies
   maladaptadas ajudam a dominante se w^2 < V (1 - m)(1 - x)/x (L - 1)/L, com L = 1 + alfa N e tudo medido na ilha de uma
   espécie, sem parâmetro ajustado. M1: acerta 98,8% dos sinais nos formatos por distância (gaussiano, achatado,
   pontiagudo) e sem dependência do trait; a melhor regra simples, 90,5%. M2: 91,5% nos assimétricos. M3: mesmo sinal com 4 e 8 espécies em
   todas as células definidas. M4: competição estreita sempre ajuda. M5: com mais imigrantes, ela precisa ser mais estreita. Se um
   lado compete mais forte que o outro, mais espécies prejudicam ou quase não mudam nada. *Erros:* 6 de 215; dois são
   falhas reais, com imigrantes muito mais fortes e a dominante já perto de não se adaptar.
   *Precedentes, cinco lidos na íntegra:* Tufto 2001 tem o modelo de uma espécie e a retroação; Ronce e Kirkpatrick 2001
   (10.1111/j.0014-3820.2001.tb00672.x) têm a quebra de simetria acima de um limiar, entre hábitats e não entre
   espécies; Case e Taper 2000 e Yamaguchi et al. 2021, a competição que agrava o fluxo gênico. Alzate et al. 2017
   (10.1111/jeb.13123) não testam a inversão: o competidor já era adaptado. Parecem novos a diluição com total fixo e a
   condição do sinal; a dominância entre espécies idênticas já está em Urban e De Meester 2009 (corrigido em 2zzzzc).
   *Falta:* prever qual estado com várias adaptadas aparece; ilhas ligadas entre si.
2zzzzc. **Robustez do mapa da inversão de sinal, em 2027-01-01. Com critérios e previsões commitados antes da rodada: 5 de 5.**
   `data-raw/genetic_dilution_robustness_theory.R`, `genetic_dilution_robustness.R` e `_analysis.R`,
   `dev/criterios-diluicao-robustez.md`; resultados em `dev/teoria-diluicao-genetica.qmd`. Cinco cenários novos de seleção e
   crescimento, 47.520 ilhas. A recursão, só com os parâmetros, acerta 98,4% de 428 sinais (R1) e passa de 90% em cada cenário
   (R3; pior, 93,9%); a condição analítica, 98,1% (R2); a regra só pelo nível de competição, 86,4%. Com crescimento menor, a
   competição precisa ser mais estreita para ajudar, em 14 de 14 combinações (R4). O estado da dominante sozinha sai certo em 265
   de 265 células (R5). *Erros, análise posterior:* os 7 da recursão previam ajuda e houve prejuízo; em 6 a dominante perde a
   adaptação em metade ou mais das réplicas. Onde isso quase nunca acontece, acerta 318 de 319. A causa provável é a deriva, não
   testada.
   *Falta:* testar a deriva nesse limite, além do que está em 2zzzzb.
Fechado sem continuação: o simulador sazonal com passo mensal (issue #97). O piloto de
identificabilidade (`data-raw/seasonal_pilot/`) mostrou que dados mensais de uma paisagem de
13 poças mal separam os modelos de comunidade; issue fechada como "not planned" em 2026-11-17.
As versões abaixo são uma sugestão: cada marco tem um critério de conclusão, e a
ordem pode mudar. Tag no formato `vX.Y.Z`, com release no GitHub.

## Itens abertos e plano de implementação (levantamento de 2026-11-17)

Levantamento de todos os itens abertos do roadmap: as caixas não marcadas e os "Falta:" que
ficaram dentro de itens marcados como feitos, sobretudo na v0.7.0. Conferido contra o código
na `main` (f3aab10). As fases 1 a 3 da especiação e a G multivariada estavam com a caixa
aberta, mas foram feitas (0.8.0); foram marcadas. Os rótulos dos blocos não são números de
versão: o número sai quando o bloco fecha.

**Bloco A, nulos e ambiente (fechado na 0.10.0 em 2026-11-21).** Itens pequenos,
dentro do pacote, que melhoram o núcleo antes de congelar a API.

1. *Nulos restritos com bordas para preditores contínuos e para o simulador.* Hoje o toro numa
   grade com bordas rejeita 6% a 25% sem relação real em `pcps_test()`, e
   `patch_permutations()` cobre só eventos (áreas). Plano: (i) estudo em
   `data-raw/validation_continuous_nulls.R` com preditores contínuos autocorrelados em grade
   com bordas, paisagem irregular (`landscape_points()`) e região em L, comparando toro,
   `rigid_permutations()`, redes de Moran (MSR, `adespatial::msr()`, em `Suggests`) e a
   Constant Moran permutation (Arthur 2024; referência não verificada, conferir antes de
   citar); (ii) implementar só o que ficar dentro de 0,04 a 0,06 de rejeição, como opção
   `null = ` em `pcps_test()`, `node_test()` e `phylo_beta_test()`; (iii) para o simulador,
   uma função que gere ambientes nulos com a mesma autocorrelação (substitutos espectrais ou
   MSR) para testar se um padrão simulado depende do ambiente. Pendências antigas que entram
   aqui: blocos aleatórios fora de grade liberais (acima de 0,07) e eventos grandes em grade
   com jitter lentos (v0.6.0), e aplicar os nulos com borda a dados reais (v0.5.2).
2. *Gerador de ambiente temporal fiel ao de Thompson et al. (2020).* `env_over_time()` é um
   AR(1) independente por sítio, sem estrutura espacial no tempo. Plano: (i) ler como o
   ambiente é gerado no código Julia dos autores e em `mcomsimr::env_generate()` (estrutura
   espacial, autocorrelação temporal, conversão em postos, que a seção de erros do artigo já
   registra) antes de escrever qualquer coisa; (ii) `env_thompson()` (nome provisório) que
   devolva a matriz sítio × passo aceita por `env_time`, com semente reprodutível e sem
   `RandomFields` (fora do CRAN), por exemplo campo Gaussiano por decomposição espectral;
   (iii) validação contra o mcomsimr com o ambiente mudando no tempo, que é o "Falta um
   ambiente que mude no tempo" da comparação da v0.2.0, com os mesmos testes KS das 80
   comparações; (iv) usar o gerador na vignette de validação no lugar do ambiente constante.
   Feito em 2026-11-19 (PR #124): `env_space_time()`, validada contra o mcomsimr e usada na
   vignette de validação; GIF em `data-raw/animation_env_space_time.R`, no artigo de validação.
3. *Competição a partir da distância entre traits*: `competition_matrix(type = "trait")`, com
   o mesmo núcleo de sobreposição de nicho que o motor evolutivo já usa (v0.7.0, "Falta").
   Feito em 2026-11-19 (branch `bloco-a-itens-3-4`), com vários eixos pelo produto das
   sobreposições.
4. *Nicho com correlação entre eixos* (matriz de largura por espécie) em `growth_rates()`, e
   paisagens que gerem vários eixos ambientais de uma vez em `landscape_grid()` (v0.7.0).
   Feito em 2026-11-19 (mesma branch): `niche_correlation()` (uma matriz para todas as
   espécies ou uma por espécie) e `landscape_grid(n_axes, axis_cor)`, com `env_axes`. Feito em
   2026-11-21 (branch `versao-0.10.0`): nicho correlacionado com `evolution` e com
   especiação, com Omega = D R D no crescimento, na resposta à seleção, na seleção de
   imigrantes, na sobreposição de nicho (`niche_overlap` e `competition_matrix(type =
   "trait")`) e em `maladaptation()`; as filhas herdam a correlação da mãe, e R = identidade
   reproduz os eixos independentes bit a bit. Falta: `sigma = 0` com correlação (recusado) e
   `mutation_var` com vários traits (já recusado antes).
5. *Dispersão variável no tempo e filtragem de imigrantes com especiação e vários traits*:
   `dispersal_time`, `kernels` e `kernel_step` com `evolution`, e `immigrant_selection` com
   `speciation` e com G multivariada, hoje recusados (artigo "Dispersal and disturbance through
   time"). É a terceira limitação do manuscrito, a única que é só engenharia. Feito em
   2026-11-19 (PR #116, d6df7f1): `simulate_evolving_metacommunity()` aceita `dispersal_time`,
   `kernels` e `kernel_step`, e `immigrant_selection` funciona com especiação e com G
   multivariada; só `mutation_var` continua recusado no motor de especiação. Sem especiação,
   a dispersão variável no tempo com vários traits já funcionava, ao contrário do que o
   manuscrito diz; corrigir o texto na revisão.
6. *Saída de "tempo desde a mudança"* no motor evolutivo, a única sugestão do ECY25-0086 feita
   só em parte. Feito em 2026-11-20: `evolution$since_change` (fim e `record_steps`) e a
   coluna `since_change` de `maladaptation()`.
7. *Ambiente sazonal e correlacionado ao longo de redes fluviais* (pedido em 2026-11-19).
   Objetivo: investigar dinâmica e persistência de longo prazo em metacomunidades fluviais,
   como as de Altermatt (2013, Aquatic Ecology, doi:10.1007/s10452-013-9450-3) e Carrara et
   al. (2012, PNAS, doi:10.1073/pnas.1119651109). A dispersão em rede dendrítica já cabe em
   `landscape_matrix()`; falta o ambiente. `env_space_time()` é estacionário, sem ciclo, e usa
   distância euclidiana, de modo que afluentes próximos em linha reta mudam juntos. Plano:
   (i) [feito em 2026-11-20: `env_seasonal()`, `river_floods()` e `disturbance` como matriz sítios x passos] componente sazonal, um ciclo determinístico com amplitude por sítio (por exemplo,
   cota ou distância ao canal) somado a variação entre anos, compondo com
   `env_space_time(ranks = FALSE)` e `env_pulse()` para cheias; (ii) covariância ao longo da
   rede, pelos modelos tail-up de Ver Hoef et al. (2006, Environmental and Ecological
   Statistics, doi:10.1007/s10651-006-0022-8) e Ver Hoef & Peterson (2010, JASA,
   doi:10.1198/jasa.2009.ap08248), já que a exponencial com distância de rede não é sempre
   positiva definida (correção em 2026-11-20, lendo Peterson & Ver Hoef 2010, Ecology, e Som
   et al. 2014, Environmetrics, pelo conector da Wiley: a exponencial da distância ao longo do
   canal é o modelo tail-down exponencial, que é válido; o que falha com distância de rede são
   modelos como o esférico. Feito em 2026-11-20: `river_covariance()` com tail-up, tail-down,
   euclidiano e pepita como componentes de variância, e `env_river()`; os PDFs de Ver Hoef et
   al. 2006 (eq. 7) e Ver Hoef & Peterson 2010 (eq. 4 e seção 2.2.1) foram lidos depois, em
   2026-11-20, e confirmam o peso como raiz do produto das frações a montante); (iii) um gerador de redes dendríticas, que entra no item (decisão do usuário em
   2026-11-19), para variar o tamanho e a forma da rede com réplicas; candidatos: optimal
   channel networks e árvores aleatórias com ordem de Strahler controlada; ler antes como os
   trabalhos de Altermatt e Carrara geram as redes; deve devolver coordenadas, a matriz de
   distâncias ao longo do canal e a direção do fluxo, para alimentar `landscape_matrix()` e a
   covariância de (ii), aceitando também redes reais. (iii) feito em 2026-11-20: `river_network()` (crescimento aleatório com `branching`, ordem de Strahler e magnitude de Shreve) e `landscape_river()` (kernel com escalas a jusante e a montante, dispersão por terra opcional, aceita redes do OCNet ou reais; OCNet é GPL-3, fica fora das dependências). Os textos completos de Altermatt e Carrara não estavam acessíveis (PMC só com resumo); as referências entram só como contexto; (iv) estudo de persistência de longo prazo com
   cheias sazonais, com a dispersão a favor e contra a corrente. (iv) feito em 2026-11-21: artigo
   `vignettes/articles/river-persistence.Rmd`, com o estudo genérico (topologia, direção da
   dispersão, cheias) e cenários inspirados no Pantanal (pulso normal, seca de 12 anos,
   regulação; guildas com rotas e tolerância à secagem do item 8, calibradas por Pompeu &
   Godinho 2006; lagoas isoladas fora da cheia), com GIF e esquema do desenho. A lição do piloto sazonal
   (issue #97) vale aqui: o gerador serve para dinâmica e persistência, não para inferência
   com poucos sítios. Referências conferidas no OpenAlex em 2026-11-19; ler os artigos antes
   de citar resultados.
8. *Dispersão e tolerância a distúrbio por espécie ou grupo de espécies* (pedido em
   2026-11-20, a partir dos cenários do Pantanal do item 7d, em que as guildas de peixes só
   diferiam em quanto emigravam e a secagem de uma lagoa eliminava todas as populações). Feito
   em 2026-11-20: `kernel_group` com `kernel_step` como matriz passos x grupos (cada grupo de
   espécies segue o seu kernel em cada passo), `dispersal_site` (multiplicadores da emigração
   por sítio e passo) e `disturbance_sensitivity` (probabilidade de a população sumir quando o
   sítio é perturbado, uma por espécie). Os padrões reproduzem os resultados anteriores bit a
   bit. Feito em 2026-11-21: `kernel_group` com seleção de imigrantes e com vários traços
   (os imigrantes e os genes de cada espécie seguem o kernel do seu grupo) e no motor
   evolutivo (`simulate_evolving_metacommunity(kernel_group = )`: um grupo por espécie
   inicial, as filhas ficam no grupo da mãe, o fluxo gênico de coesão segue o kernel do grupo
   e a saída devolve o grupo de cada espécie). Com todos os grupos na mesma matriz, o
   resultado é idêntico bit a bit ao de um `kernel_step` vetorial. Falta: a fissão por
   distância continua usando o kernel de `landscape` para todos os grupos (como já fazia com
   `kernels`); decidir se deve seguir o kernel do grupo. Cenários do Pantanal refeitos com as
   guildas em 2026-11-21 (item 7, iv).

Ordem sugerida para o que falta: 2, 1, 3, 4, 6, 7. Os itens 2, 3 e 4 foram feitos em 2026-11-19; o estudo (i) do item 1 foi feito em 2026-11-20 (200 réplicas, seis nulos: livre, toro, MSR, shift-rotate ad hoc, substituto paramétrico por postos e variograma de Viladomat et al. 2014; a Constant Moran permutation saiu porque Arthur 2024/2025 trata de nulos de redes). Nenhum nulo ficou entre 0,04 e 0,06 em todos os casos: todos ficam liberais quando o alcance se aproxima do tamanho da paisagem. O variograma foi o melhor (média 0,062, máximo 0,09), seguido do paramétrico (0,066, máximo 0,10); MSR falha na região em L (até 0,23) e o toro na grade com alcance 5 ou mais (0,10 a 0,14). Resultados em `vignettes/articles/whole-tree.Rmd`. (ii) feito em 2026-11-20 por decisão do usuário, apesar do critério de 0,04 a 0,06 não ter sido atingido: `env_surrogates()` e `null = "variogram"`/`"parametric"` em `pcps_test()`, `node_test()` e `phylo_beta_test()`, com o aviso sobre alcances grandes; o estudo foi rodado de novo com o código do pacote. (iii) feito em 2026-11-20: `env_surrogates()` aceita uma paisagem (devolve paisagens com `env` ou `env_axes` trocados, com as distâncias da paisagem, inclusive toro) e matrizes `env_time` (o paramétrico move a série inteira de cada sítio). Item 1 concluído. Nulos com borda aplicados a dados reais em 2026-11-20 (`data-raw/real_data_nulls.R`, dafnídeos e anuros, com `env_surrogates(lonlat, strata)`), fechando a pendência da v0.5.2. O 2 é o mais curto e fecha uma validação antiga; o 1 é um
estudo de validade com resultado incerto e pode virar artigo próprio se nenhum nulo passar.

**Bloco B, especiação: comparação e experimentos.** Fase 4 (gen3sis, GPL, e MESS, sem
licença, só em `data-raw`, com medida de custo) e Fase 5 (persistência contra especiação nas
pontas com verdade conhecida; neutralidade regional contra taxas por ramo). Decisões
pendentes: nome final (recomendado manter `simulate_evolving_metacommunity()`; o nome
provisório `simulate_diversification()` não foi exportado) e o mapa de aninhamento como
artigo. Depois da Fase 4, o preprint pode ganhar a comparação. Da quinta limitação do
manuscrito: repetir as três replicações (Leibold et al. 2019, Urban & De Meester 2009,
Hajian-Forooshani & Chase 2026) com mais réplicas e uma varredura dos parâmetros centrais de
cada uma, em `data-raw`, para mostrar que as diferenças relatadas não dependem do ponto
escolhido. Serve de resposta pronta se a revisão pedir. Drivers em `data-raw/blockB/`
(PR #117, d9deb7f), com execução em blocos retomável; rodando no Mac a partir de 2026-11-19,
depois do lote Stan, de uma cópia congelada do pacote (custo estimado em cerca de 57 CPU-h,
3,5 a 5 h com 16 núcleos). Rodou em 7 h 20 min em 2026-11-19; resumo em
`data-raw/blockB/README.md` (`summarise_blockB.R`, tabelas em `blockB_summary.rds`). Nada
inverte uma conclusão. Mudanças a levar aos artigos de replicação e à revisão do manuscrito:
Leibold (persistência com 500 réplicas, robustez à extinção de manchas, `Vm` alto dá
neutralidade regional sem dominância local); Urban (vantagem do primeiro a chegar 76% e 74%,
não 84% e 72%; a inversão com variação permanente e a vantagem de quem evolui por mutação
dependem do contraste ambiental, o que qualifica a frase do manuscrito sobre variação
permanente); Hajian (sem mudança a 15%, não a 15% a 20%; comparação com o controle; direção
dada pela dispersão robusta à duração e à intensidade do pulso). Os três artigos de
replicação foram atualizados em 2026-11-19 (PR #122, 92a29d6), com uma seção de réplicas e
varreduras em cada um. Falta só levar ao manuscrito, na revisão do JBI: a frase sobre variação
permanente (Urban), a persistência com 500 réplicas (Leibold) e a extensão sem mudança (Hajian).

**Bloco C, inferência por ABC: robustez (fechado na 0.12.0 em 2026-11-26; (vi) adiado;
piloto do (xiii) feito em 2026-11-27).** Estudos em `data-raw`, sem mudança de API, exceto
o primeiro e o oitavo: (i) estatística de sinal dos traits em `summary_stats()`, para recuperar `lambda`
(v0.3.0; **fechado em 2026-11-23 com resultado parcial**, `data-raw/abc_lambda.R`: `niche_k`
e `niche_dist_cor`, da posição de nicho realizada, levam `lambda` de R² 0 a 0,26 com 30
espécies em 25 sítios e a 0,34 com 100 espécies em 100 sítios, quase o mesmo que o K dos
ótimos simulados, inobservável (0,40 e 0,37), mas abaixo do critério; com incidência, 0,05 e
0,17. Como nem os ótimos passam de 0,4, `lambda` parece pouco identificável a partir de uma
única árvore, qualquer que seja a estatística (interpretação nossa). Com isso o ABC dos anuros
não foi refeito: com incidência em 40 lagoas, `lambda` continuaria sem recuperação); (ii) PPC com modelo mal especificado de fato: filtro urbano conservado na filogenia
nos anuros, contra competição, que também testa a falha do MPD na `vignette("abc")`
(**feito em 2026-11-24**, `data-raw/abc_conserved_filter.R`; ver 2d: o filtro conservado não
explica a falha, e o PPC tem poder de 23% a 39% no MPD);
(iii) colonização limitada a partir do pool regional (**feito em 2026-11-24**, `data-raw/abc_colonisation.R`; ver 2e: lida como competição sem o modelo alternativo, mas não explica toda a competição dos anuros); (iv) validação cruzada por blocos numa
paisagem maior e sem toro (**feito em 2026-11-24**, `data-raw/abc_cv.R`; ver 2f: blocos rejeitam o modelo errado só 1,9 pp a mais na grade de 100 sítios sem toro, abaixo do critério); (v) árvore e paisagem variando entre simulações e detecção
imperfeita (**feito em 2026-11-24**, `data-raw/abc_variable_design.R`; ver 2g: só `lambda` perde, de 0,43–0,53 para 0,32); (vi) likelihood sintética por sítio para PSIS-LOO (baixa prioridade); (vii) (**feito em 2026-11-25**, DOI 10.15468/dl.g4gz8u; ver 2i) DOI de download do GBIF para os pools de
`anurans` (exige a conta do usuário); (viii) da quarta limitação do manuscrito: estatísticas que tornem `ne_ratio` e G
identificáveis sem ótimos ancestrais conhecidos, como a variância fenotípica dentro das
populações e a divergência entre populações relativa à distância (tipo QST), testadas com
`abc_recovery()` nos desenhos do artigo, e um guia curto de desenho amostral na `vignette("abc")`. Prioridade alta entre os itens do bloco.
**(viii) feito em 2026-11-23:** `population_stats()` e `data-raw/abc_identifiability.R`, com
ótimos conhecidos ou sorteados de priors e G constante ou definido por mutação. Só com as
médias, G já era recuperado (R² 0,89 a 0,92), V_E e Ne/N não; com as estatísticas novas, V_E
chega a 0,72 a 0,96 e Ne/N a 0,34 a 0,61 (critério atingido em 4 de 8 casos, pior sob
aquecimento com mutação). O número de populações pesa mais que o de indivíduos por população;
a segunda amostragem ajuda Ne/N só no ambiente estático com G constante (+0,10), o que
deixa o (x), com mudanças entre gerações em vez de entre duas amostragens 50 passos
distantes, ainda em aberto.

Acrescentados em 2026-11-23, depois da iteração com os dados do Leandro (Ne e parâmetros
genéticos pedindo ajuste fino): (ix) reparametrizar G e Ne (**feito em 2026-11-25**, `data-raw/abc_g_ne.R`; ver 2h: G/Ne recuperado, Ne não). Pelas equações de Lande, a deriva
das médias tem variância proporcional a G/Ne e a resposta à seleção a G/(sigma^2 + P); com
abundâncias e médias, o que se informa é G e a razão G/Ne, e Ne sozinho só se G estiver bem
determinado. Estimar `log(G/Ne)` e G em vez de `ne_ratio` e G e comparar a recuperação com
`abc_recovery()` (hipótese nossa, não testada). Como o `abcrf` estima um parâmetro por vez, a
correlação entre G e Ne não aparece nos posteriores marginais; (x) (**feito em 2026-11-25**, `temporal_step` e `data-raw/abc_temporal_drift.R`; ver 2j: Ne/N ganha no máximo 0,07) estatística temporal de
deriva para o (viii): variância das mudanças nas médias entre gerações, com dados repetidos
no tempo, que deve informar Ne mais que qualquer ajuste do ABC; (xi) (**feito em 2026-11-25**, `abc_calibrate()`; ver 2k) recalibração dos
intervalos do ABC-RF por cobertura em pseudo-observações (ideia de Prangle et al. 2014 e
Rodrigues, Prangle & Sisson 2018), implementada aqui, sem depender do `abc`; os testes
estendidos da Fase 4 mostraram que os intervalos são aproximados; (xii) (**feito em 2026-11-26**, `abc_sequential()`; ver 2l) ABC-RF sequencial para
priors largos: ajustar, simular de novo na região plausível e ajustar outra vez (Dinh et al.
2025, *Statistics and Computing*, doi:10.1007/s11222-025-10748-x); (xiii) neural posterior
estimation, que dá posteriores conjuntos (**piloto feito em 2026-11-27** com o
`neuralsbi`; ver 2m). Decidido em 2026-11-23: o `abctools` (Nunes & Prangle 2015, doi:10.32614/RJ-2015-030;
CRAN 1.1.8) não entra. Ele depende do `abc` (GPL), e todas as funções supõem ABC por rejeição
ou regressão; nenhuma recebe saída do `abcrf`. A seleção de estatísticas que ele oferece
(Joyce & Marjoram 2008; Nunes & Balding 2010; Fearnhead & Prangle 2012) não cria a informação
que falta para Ne, a tolerância não existe no ABC-RF, e a cobertura já é medida por
`abc_recovery()`.

Leitura para o bloco C, do *Handbook of Approximate Bayesian Computation* (Sisson, Fan &
Beaumont, eds., Chapman & Hall/CRC, 2018, doi:10.1201/9781315117195; PDF do usuário, sumário
conferido em 2026-11-23; páginas do livro). Prioridade alta: cap. 5, "Summary Statistics"
(Prangle, p. 125), seções 5.1 (suficiência), 5.3 (seleção de subconjuntos), 5.4 (projeções:
PLS, regressão, boosting), 5.5 (likelihood auxiliar), 5.6 (escolha de modelos, erro local) e
5.7 (qual método usar), para (viii) a (x); cap. 8, "High-Dimensional ABC" (Nott, Ong, Fan &
Sisson, p. 211), 8.2.1 (ajuste marginal) e 8.2.3 (Gaussian copula ABC), que montam um
posterior conjunto a partir de marginais, a limitação do `abcrf` com G e Ne correlacionados
(ix); cap. 20, "ABC in Ecological Modelling" (Fasiolo & Wood, p. 597), 20.1.2 (modelos de
espaço de estados) e 20.1.3 (likelihood sintética contra ABC com tolerância), para (x) e (vi);
cap. 18, aplicação aos pigmeus (Estoup et al., p. 541), fluxo completo com ABC-RF: escolha de
modelos (18.3.1), estimação (18.3.2) e checagem do posterior do modelo (18.3.3), o mais
próximo de `abc_choose()`, `abc_fit()` e `abc_ppc()`. Para itens específicos: cap. 6,
"Likelihood-Free Model Choice" (Marin, Pudlo, Estoup & Robert, p. 153), 6.3 e 6.4, para
validar a leitura de `abc_choose()`; cap. 12, "Approximating the Likelihood in ABC"
(Drovandi, Grazian, Mengersen & Robert, p. 321), 12.2 (likelihood sintética) e 12.4
(empirical likelihood), para (vi); cap. 4, "ABC Samplers" (Sisson & Fan, p. 87), 4.4 (SMC),
para (xii); cap. 7, "ABC and Indirect Inference" (Drovandi, p. 179), 7.3 e 7.4, estatísticas
a partir de um modelo auxiliar; cap. 3, "Regression Approaches for ABC" (Blum, p. 71), 3.2.5
(transformações de parâmetros) e 3.2.6 (shrinkage), para (ix) e (xi); cap. 10, "Asymptotics
of ABC" (Fearnhead, p. 269), 10.2.4 (erro de modelo) e 10.5; cap. 11, "Informed Choices"
(Ratmann, Camacho, Hu & Colijn, p. 289), testes de equivalência e o pacote `abc.star`,
complementar ao `abc_ppc()` (baixa prioridade). Ordem de leitura sugerida: 5, 8.2 e 20.

*Lidos em 2026-12-29:* o cap. 5 (5.1 a 5.5 e 5.7; faltam os detalhes de 5.3.1 e 5.5.1 e a escolha
de modelos, 5.6), a seção 8.2 e o cap. 20 inteiro. Do cap. 5: não há método melhor em geral, e o
conselho é comparar opções no próprio problema com as mesmas simulações; o ABC-RF já é do grupo
das projeções (interpretação nossa). Do cap. 20: a escolha das estatísticas costuma ser a etapa
mais demorada e arbitrária; no exemplo dos roedores, boa parte das 17 estatísticas são
coeficientes de modelos simples ajustados à série (autorregressão polinomial, regressão cúbica
das diferenças), mais autocovariâncias e pontos de virada. A likelihood sintética tolera muitas
estatísticas, mas as supõe normais e exige muitas simulações a cada valor dos parâmetros.
Da seção 8.2: trata de juntar os posteriores de vários parâmetros, não de escolher estatísticas.
O ajuste marginal (8.2.1) troca as marginais de uma amostra conjunta por marginais mais precisas
e mantém a dependência da amostra, que pode estar errada. A cópula gaussiana (8.2.3; Li et al.
2017, citado no capítulo, não lido) estima a correlação de cada par numa ABC só com as
estatísticas daquele par e a junta às marginais; no exemplo de brinquedo, o erro da margem de
dois parâmetros fica estável de 2 a 250 parâmetros, enquanto o da rejeição cresce. Supõe
dependência gaussiana entre pares, e a matriz pode sair não positiva definida.
**(xv) Posterior conjunto por cópula gaussiana (ideia, não rodada; baixa prioridade).** As
marginais do `abcrf` já existem; a correlação de cada par sairia de uma ABC por rejeição com as
duas previsões da floresta como estatísticas (combinação nossa dos caps. 5 e 8, não testada),
sem simular de novo. Serve quando interessa a combinação de parâmetros (G e Ne; competição e
largura de nicho) e para sortear o `abc_ppc()`. Não melhora o R² de cada parâmetro. Antes de
rodar: medir a cobertura conjunta com o que se usa hoje (`abc_ppc()` combina os pesos das florestas por linha da tabela, uma aproximação) e comparar com o piloto
de `neuralsbi` (xiii), que já dá posterior conjunto.

**(xiv) Estatísticas de modelos auxiliares (aprovado pelo usuário e rodado em
2026-12-29; resultado em 2zzzn).** O texto abaixo é o plano, escrito antes da rodada. Ajustar modelos simples a cada simulação e usar os coeficientes como
estatísticas. Candidatas, uma família por parâmetro (todas hipóteses nossas, não testadas):
   - `sigma_mean`: resposta quadrática de cada espécie ao ambiente (GLM), resumida pela média e
     pelo desvio da curvatura entre espécies; com visitas repetidas, o mesmo num modelo de
     ocupação, para separar nicho estreito de detecção baixa (pergunta 5);
   - `lambda`: sinal filogenético dos ótimos estimados pelo GLM, com peso pela precisão de cada
     um. Teto provável baixo: com os ótimos verdadeiros o R² foi 0,40 (`abc_lambda.R`);
   - `inter_max`: duas candidatas, a comparar entre si.
     **(a) Principal: momentos dos coeficientes de interação.** Barbier, Bunin & Leibold (2025,
     *Peer Community Journal* 5: e1, doi:10.24072/pcjournal.483; lido inteiro, sem o apêndice)
     simulam metacomunidades Lotka-Volterra e mostram que os coeficientes par a par quase nunca
     são recuperáveis, mas a média deles é, com robustez, e o desvio-padrão um pouco menos,
     mesmo quando cada coeficiente sai errado. O método deles regride a abundância de cada
     espécie na das outras, dada a capacidade de suporte no sítio. No nosso modelo, sem
     dispersão e no equilíbrio, vale a mesma relação linear: `N_i = (r_i(E) - 1)/a_ii -
     soma_j (a_ij/a_ii) N_j` (derivação nossa, de `N' = rN/(1 + aN)`). E o nosso parâmetro já é
     um momento: com coeficientes U(0, `inter_max`), a média é `inter_max`/2 e o desvio
     `inter_max`/raiz(12). Estatísticas: a inclinação comum de `N_i` contra a soma das outras
     espécies, dada a curva de nicho, e a variação dessa inclinação entre espécies. Uma
     regressão por par não cabe: eles usam 4.096 sítios sem erro e com a capacidade de suporte
     conhecida; nós, 25 sítios, 30 espécies e nicho estimado.
     **(b) Comparação: resumos da VCV residual de um JSDM** (média, desvio, proporção de pares
     negativos). Barbier et al. não a consideram caminho adequado para os efeitos diretos,
     porque ela agrega efeitos líquidos que mudam com a composição de cada sítio; se (a) não
     superar (b), isso também é resultado. A correlação residual detecta competição, mas o
     tamanho dela depende da prevalência e não mede a força, e o sinal negativo some em grão
     mais grosso que o do processo (Zurell, Pollock & Thuiller 2018, doi:10.1111/ecog.03315;
     duas espécies em ambiente homogêneo); em dados reais mistura ambiente não medido (König et
     al. 2021, doi:10.1111/jbi.14106; aves da Suíça, associações deslocadas para valores
     positivos). A favor: em Ovaskainen, Rybicki & Abrego (2019, doi:10.1111/ecog.04444) as
     métricas do JSDM separaram mais aspectos dos cenários que as outras, mas a força da
     competição não era um dos fatores.
     **Condições do teste, para (a) e (b):** prevalência entre as estatísticas; grão do sítio, e
     repetir com sítios vizinhos agregados; repetir com um gradiente que atua e fica fora do
     ajuste; resultado por faixa de dispersão, porque em Barbier et al. o desvio-padrão depende
     de a composição ser limitada por dispersão ou seguir o ambiente; e `type = "random"` além de
     `"phylo"`, porque a teoria dos momentos supõe interações sem estrutura e a nossa competição
     filogenética tem. A inclinação da associação contra a distância filogenética fica como
     exploratória: depende da estrutura par a par, a parte que eles não recuperam.
     Custo por ajuste em uma simulação (convergência não conferida): GLM com correlação dos
     resíduos de Dunn-Smyth 0,02 s, `ecoCopula` 0,25 s, `gllvm` com duas variáveis latentes
     0,64 s; (a) não foi medido.
     Extensão: separar média e desvio dos coeficientes em dois parâmetros, hoje presos um ao
     outro por `inter_max` (dá para passar a matriz pronta, sem mudar o pacote);
   - `log_dispersal`: partição da variação da composição entre ambiente e espaço;
   - séries: coeficientes de uma autorregressão da abundância por espécie, na linha do cap. 20.
     Pede levantamentos seguidos; os cinco do desenho atual estão a 50 passos um do outro.
   Antes de rodar: fixar o critério e commitar (ponto de partida: o da pergunta 2, ganho de R²
   de 0,05 ou mais com cobertura de 0,85 ou mais), usar 2.000 ou mais casos de teste, contar os
   GLM que não convergem e fazer piloto do custo. As tabelas atuais guardam só as estatísticas,
   então é preciso simular de novo. **Número de sítios: 25, 100 e 400**
   (decisão do usuário em 2026-12-29), sempre com 30 espécies, para isolar o efeito dos sítios.
   Motivo: com 100 sítios e 100 espécies o R² de `inter_max` foi 0,96, contra 0,82 com 25 e 30
   (`abc_lambda.R`), mas os dois mudaram juntos. Custo por simulação, em uma medição: 0,16 s,
   0,49 s e 3,2 s, ou cerca de 7 min, 20 min e 2,2 h para 20 mil simulações em 8 núcleos, sem
   os modelos auxiliares. Os 4.096 sítios de Barbier et al. ficam fora: com 1.024 já são 16 s
   por simulação, e o alvo aqui são os momentos, não cada par.
   *Feito em 2026-12-29* (`data-raw/abc_auxiliary.R`, 2zzzn): `inter_max` pelos momentos (a), não
   pelos resíduos (b); `sigma_mean` e `log_dispersal` também melhoram, `lambda` não. Não testados:
   o modelo de ocupação com visitas repetidas, a autorregressão das séries e a separação entre
   média e desvio dos coeficientes.
   Fica em `data-raw/`; função no pacote só depois da 1.0.0.

**Bloco D, indivíduos e traits (ponte Leibold–Januario).** (i) vários traits por indivíduo e
traits de indivíduos que afetem a dinâmica (hoje são sorteados depois); (ii) cruzar com
dispersão e extinção de manchas (cenário 9); (iii) nulo de T_PC.PR levemente liberal na cauda
inferior (0,068 contra 0,04): sortear médias de população com o denominador observado;
(iv) `food_web_rates()` com várias espécies por nível; (v) cenário 8 de `history_rates()`
(mudanças de taxa por Poisson em eventos de reembaralhamento); (vi) `alpha` matricial no OU,
como `mvOU()`, e taxas por ramo vezes uma matriz.

**Bloco E, DAMOCLES.** Segue o plano do artigo (`dev/plano-artigo-damocles.md`): S1 e S3 feitos,
verossimilhança integrada no pacote (PR #161), S4 fechado com o S1; S2, S6 e S8 feitos; do S5
(dependência espacial) falta só o ajuste com blocos desiguais, e o S7 (incerteza da árvore) não
foi rodado. Variantes ainda não feitas: colonização dependente do tempo (`gamma_td`),
modelos com traits discretos (`model = 1, 2` do pacote), amostragem incompleta do pool, taxas
por época, ligação com a saída de `simulate_metacommunity()`. A suspeita de que o teste contra
partições aleatórias fosse liberal foi resolvida no S1 (calibrado com o qui-quadrado e o
bootstrap; a partição ficou só como diagnóstico, e o S4 foi fechado com essa evidência).

**Bloco F, fluxo biogeográfico de Benício et al. (2021).** É a lista da antiga seção v0.8.0,
que saiu com outro conteúdo (eco-evolução). Já há partes: `observe_detection()` (detecção
imperfeita), `region_pool()`, `arrival_ages()` e `as_herodotools()`. Faltam: árvore e regiões
geradas juntas (GeoSSE), filtragem por traits discretos na comunidade, duas regiões com pools
próprios, e a camada de análise (iNEXT, Rao nos nós, GeoHiSSE, FiSSE e ES-sim, LTT por região,
DEC, MPD e MNTD em três extensões, clima e topografia, RPANDA, ClaSSE, SBEARS), tudo pelos
pacotes de referência em `Suggests`. Sobrepõe-se ao artigo do DAMOCLES e à ideia do Januário
(persistência por traits); decidir o escopo depois do S3.

**Bloco H, arquitetura genética (primeira limitação do manuscrito).** O motor assume
fenótipos Gaussianos e G constante ou resumida numa variância por população, o que parece ser
o que faltou nas replicações de modelos individuais. Plano em duas etapas: (i) G dinâmica com
equilíbrio mutação, seleção e deriva por população (redução de Bulmer transitória, não só a
permanente que já existe), que cabe no motor atual; (ii) só se (i) não bastar para a
dominância local de Leibold et al. (2019), um módulo opcional de poucos locos de efeito grande,
validado contra a replicação com indivíduos. Reprodução sexuada e ligação ficam fora. Estudo
primeiro, API depois; não bloqueia o CRAN.
Etapa (i) feita em 2026-11-22: `variance_selection = "sexual"` (desequilíbrio de ligação que a
recombinação reduz à metade por geração; `TRUE` = `"clonal"`, permanente). Nas três formas de
recrutamento do artigo do Leibold (`data-raw/bulmer_leibold2019.R`, 60 rodadas), a redução
transitória se comportou quase como sem erosão (G 45--112, d de -4 a -26; 97--100% de manchas
compartilhadas a partir de G = 200, 92--95% com a espécie pré-adaptada a partir de zero) e não
gerou dominância local.
Etapa (ii) feita em 2026-11-22: `loci` em `evolution_control()` (locos diploides bialélicos
aditivos, fórmula de Wright com o termo que purga variância perto do ótimo; Beverton-Holt e
loteria). Parâmetros do modelo deles conferidos no artigo e no código publicado (10 locos,
0,05 por cópia, mutação 1e-4 por alelo, sem variância inicial). Estudo
(`data-raw/loci_leibold2019.R`, 120 rodadas): nenhuma configuração deu dominância local (no
máximo 4% de manchas trocadas); com mutação 1e-4 a purga deixa G em 1,5--1,8 e o resultado é
species sorting; só com 1e-2 há neutralidade regional. Bloco H fechado. Seleção mais forte
(SI deles, Table S2: seleção só na sobrevivência, fecundidade independente do fenótipo):
`data-raw/sigma_leibold2019.R`, 480 rodadas com sigma 6,7 (mesma curvatura de W por geração)
e 11,5 (mesmo W no outro tipo de mancha). Com locos, a purga fica mais forte (G 0,15--0,66) e o
resultado continua species sorting (98--100% pré-adaptadas com Nm 1 e 10); com G constante,
quase nada muda (43--52% trocadas com Nm 1). A força da seleção não explica a dominância
local deles; seção "Stronger selection" no artigo. Corrigido de passagem: `sample_individuals()` com
`mutation_var` lia a matriz de variâncias por casamento parcial de nome.

**Bloco I, metacomunidades multitróficas (pedido em 2026-11-19; fechado em 2026-11-29, ver 2v).** Estender o modelo de
Thompson et al. (2020) de `simulate_metacommunity()`, hoje de um nível trófico (nicho abiótico
e competição de Beverton-Holt), para vários níveis, no quadro de Guzman et al. (Ecology
Letters, doi:10.1111/ele.13162), em que os níveis diferem em dispersão e escala espacial.
Protótipo de (i), (ii) e (v) feito em 2026-11-29 (`trophic_control()`, ver 2o).
Dados de Livingston et al. (2017) e replicação feitos em 2026-11-29 (ver 2p): empírica exata,
qualitativa falhou. Banco de dormência e cisto feitos em 2026-11-29 (`dormancy_control()`, ver
2q): o cisto explica a queda do efeito do predador com o distúrbio, não o C3. Mecanismo post
hoc (ver 2r): com dispersão do predador 5–10 vezes menor que a das presas, C1–C3 passam.
Evolução de traits tróficos (vii) feita em 2026-11-29 (ver 2s): `trait_attack` e
`adaptive_dynamics()` reproduzem os x* de Guariento et al. (2026). Extensão espacial (d) feita
em 2026-11-29 (ver 2t): a dispersão mantém variação local de defesa só com taxas altas, e a
regional depende de o predador dispersar. Teste D5 (ver 2u): a explicação do pico pelo déficit
do fenótipo vizinho foi refutada. Teste preditivo (ver 2zi, 2026-12-01): nenhum dos mecanismos de dispersão,
nem a interferência, reproduz a queda do efeito do predador com o distúrbio. Recurso reposto e cistos
(ver 2zk) também não: a fração única do Didinium cai pouco e começa alta demais. A escala
do protocolo (ver 2zm) também não; réplica fechada como parcial. Escala espacial da dispersão após o D5 (ver 2zo): rejeitada. Seleção de habitat e evolução da
propensão (ver 2zp): motor validado; V2b e V2c falham. Réplica do desenho do artigo (ver 2zq):
Tabelas 1 e 2 reproduzidas, R0 a R3 passam.
Abertos após o D5 (2026-11-29): (a) testar, com critérios fixados antes, a interpretação da
escala espacial da dispersão, por exemplo mantendo constante a dispersão por unidade do
gradiente de K (d_N proporcional ao número de sítios) e verificando se o pico de 10 e 20 sítios
coincide; feito em 2026-12-01 (ver 2zo): rejeitada, a variância regional segue a escala difusiva e o pico local não segue nenhuma; (b) feito em 2026-12-02 (ver 2zp e 2zq): motor validado, réplica do desenho do artigo passa em R0 a R3; estratégias de dispersão além da passiva com taxa fixa: seleção de
habitat demográfica e evolução da propensão a dispersar de presa e predador, como em McPeek,
Resetarits & Holt (2024, Phil. Trans. R. Soc. B 379, 20230126, doi:10.1098/rstb.2023.0126,
conferido no Crossref), que mostram que a seleção de habitat distorce mais as abundâncias que a
dispersão passiva; só então o trabalho entra em `R/cite.R` e `inst/CITATION` como referência de
função.
Plano: (i) ler Guzman et al. e os modelos espaciais de teias já publicados antes de escrever
código, entre eles Pillai et al. (2011, PNAS, doi:10.1073/pnas.1106235108), Gravel et al.
(2011, PLoS ONE, doi:10.1371/journal.pone.0019374) e Haegeman & Loreau (2014, Ecology
Letters, doi:10.1111/ele.12214), e escolher um como alvo de replicação; (ii) matriz de
interações com sinais (consumo e competição) e resposta funcional de tipo II por par
consumidor-recurso, mantendo o nicho abiótico por espécie; (iii) dispersão, kernel e
extinção por nível trófico, para os cenários de Guzman et al.; (iv) ligação com o que já
existe: `food_web_dynamics()` (três níveis de McPeek 2017, sem espaço, eco-evolutivo) e
`food_web_rates()`, e com o motor evolutivo, para traits que mudam a interação; (v)
validação contra o caso de um nível (deve reproduzir `simulate_metacommunity()` exatamente)
e contra o modelo escolhido em (i); (vi) estatísticas por nível em `summary_stats()` e nos
artigos (alfa, beta e gama por nível, persistência); (vii) **evolução de traits tróficos
(pedido em 2026-11-29)**, para o modelo se aproximar de Guariento et al. (2026, Ecology
107(9), doi:10.1002/ecy.70518, conferido no Crossref), teia em diamante (recurso logístico,
fenótipos de presa, um predador, respostas lineares) em que a presa aloca entre competição e
defesa: consumo g·x e vulnerabilidade f·x^α, com x entre 0 e 1 e α a forma do trade-off (forte
< 1, neutro = 1, fraco > 1); resultados: com α ≤ 1 vence sempre o x máximo, com α > 1 há uma
estratégia singular ESS e CSS que fica mais defendida com mais recurso, e a evolução desfaz a
coexistência entre fenótipos. Plano: (a) permitir `evolution` junto com `trophic`, com o trait
evolutivo sendo a alocação x de cada espécie (média genética por população, mudança por
seleção G·∂w/∂x, como no motor atual para o ótimo de nicho, e mutação e deriva como já
existem), e as taxas de ataque como funções de x dadas pelo usuário (trade-off g·x e f·x^α
como caso padrão); (b) ferramentas de dinâmica adaptativa a partir do equilíbrio ecológico de
um residente: fitness de invasão, gradiente de seleção, classificação da estratégia singular
(ESS, CSS, ramificação) e PIP em ggplot2, para reproduzir a figura 4 deles; (c) validação
com critério fixado antes de rodar: os x* analíticos com os parâmetros da Table S1 deles
(d_N 0,3, d_P 0,2, f 4, g 5, e_N = e_P 0,1, λ 1, r = K) são 0,74, 0,37, 0,18 e 0,074 para K 5,
10, 20 e 50 com α = 2, e x = 1 com α ≤ 1; a versão de genética quantitativa e a de clones
devem convergir a eles; um piloto com 50 clones fixos e chuva de sementes no modo
determinístico de `trophic_control()` já chegou a 0,75, 0,38, 0,19 e 0,08 (x = 1 com 99,8%
a 100% da biomassa com α ≤ 1), em scratchpad, ainda não registrado; (d) extensão espacial,
que o artigo não trata: fenótipos e predador dispersando entre sítios ao longo do gradiente
de K, para perguntar se a dispersão mantém a variação de defesa que a evolução elimina
localmente. Depende do motor trófico de (ii); fazer depois da validação contra Haegeman &
Loreau (2014). Rafael Guariento é o primeiro autor. Mexe na API do motor, então pesa na
decisão de fazer antes ou depois do CRAN; recomendação: estudo e protótipo antes, API
depois do bloco A. Combina com o item 7 do bloco A (redes fluviais, em que consumidores e
recursos dispersam de modos diferentes ao longo da corrente). A Melissa Guzman é coautora de
Thompson et al. (2020) e primeira autora do quadro multitrófico; o e-mail a ela segue
pendente de decisão do usuário. Referências conferidas no OpenAlex em 2026-11-19 (só os
metadados); ler os artigos antes de citar resultados.

**Bloco J, artigo-vitrine de desenho de estudos de simulação (pedido em 2026-11-19).** Com
as adições recentes (ambiente no espaço e no tempo, nicho em vários eixos, competição por
traits, especiação, genética quantitativa, nulos com borda), falta um artigo longo no site que
mostre como desenhar um estudo de simulação a partir do tipo de pergunta, servindo de vitrine
do que o pacote faz. Plano: (i) organizar por pergunta, não por função, por exemplo: um método
detecta o processo X (erro tipo I e poder, com `run_scenarios()` e nulos)?; como a dispersão e
o nicho moldam alfa, beta e gama?; o que persiste sob ambiente que muda no tempo?; a evolução
de traits ou a especiação altera o padrão filogenético esperado?; quais parâmetros os dados
permitem estimar (ABC, `abc_recovery()`)?; (ii) em cada caso, o mesmo roteiro: pergunta,
fatores e níveis, réplicas, estatísticas resumo, nulo ou referência, custo computacional e uma
figura; (iii) apontar para os artigos que aprofundam cada caso (avaliação de métodos,
replicações, genética quantitativa, mapa de aninhamento) em vez de repeti-los; (iv) resultados
pré-computados em `data-raw/`, para o pkgdown não rodar simulações longas; (v) entrar na barra
de navegação como porta de entrada da seção "Simulating data". Depende de a API do bloco A
estar estável; recomendação: escrever depois do bloco A e antes da 1.0.0, e usar o texto
também no preprint.
(vi) *Comparação de velocidade com pacotes parecidos (pedido pelo usuário em 2026-12-30).* Quanto
tempo cada um leva para fazer a mesma coisa. Uma tarefa por tipo de modelo, e só entra no par quem
de fato a faz; o que não tem equivalente fica como "não faz", sem tempo:
- metacomunidade com nicho, competição e dispersão (Thompson et al. 2020): `mcomsimr`, cuja
  equivalência já foi conferida (`data-raw/validation_mcomsimr.R`), e o `mrangr` (preprint,
  doi:10.32942/x2fq0w; Lotka-Volterra em grade), se der para igualar o modelo;
- loteria com nicho, do neutro à filtragem: `MCSim` (Sokol et al. 2017, doi:10.1111/oik.03690);
- comunidades locais com imigração filtrada de um pool: `ecolottery` (Munoz et al. 2018,
  doi:10.1111/2041-210x.12918). Usa coalescência, sem simular o tempo, então deve ser mais rápido
  nesse caso; dizer isso no texto;
- montagem por traits na filogenia (filtragem e exclusão competitiva) e escolha de modelo por ABC:
  `CAMI` (Ruffley et al. 2019, doi:10.1002/ece3.5773), contra `assemble_community()` e
  `abc_choose()`;
- só se houver tarefa em comum: `roleR`, `gen3sis` e `MESS` (este em Python) para o modelo com
  especiação, e `rcoalescence` (Thompson et al. 2020, doi:10.1111/2041-210x.13451) para o neutro
  espacial.
*Regras, fixadas antes de medir:* (1) conferir primeiro que os dois dão o mesmo resultado, na média
e na variação entre réplicas (riqueza alfa, beta e gama, abundância total), senão o tempo não se
compara; (2) mesmos sítios, espécies, passos ou gerações, e mesma saída guardada; (3) três tamanhos
(25 × 6, 100 × 20 e 400 × 50 sítios × espécies), um núcleo, mediana de várias repetições, sem contar
a instalação nem a compilação; (4) mostrar também a memória e o tempo de 1000 simulações, que é o
que pesa na ABC, com e sem paralelo; (5) informar versão, commit, data e máquina; (6) publicar os
casos em que o comdynamite perde; (7) ao lado do tempo, uma tabela do que cada pacote faz, porque
um motor mais geral custa mais por passo.
*Cuidados:* os outros pacotes só são instalados e rodados, em `data-raw/`; nada do código deles é
copiado, e nenhum vira dependência. Em 2026-12-30, `mcomsimr` e `CAMI` não
declaram licença (só ler e rodar), e o `rcoalescence` não está no CRAN. Medir depois de "Passo dos
motores mais leve, em R puro" (seção "Depois da 1.0.0"), ou medir antes e depois, para o número do
artigo não envelhecer logo. Por isso esta parte pode sair depois da 1.0.0, sem segurar o resto.

**Bloco K, projeto FUNDECT/CNPq "Reconciling phenotypic evolution with metacommunity theory" (fechado em 2026-11-29: (i), (ii) e (iv) feitos, (iii) coberto; ver 2n, 2w e 2x)
(pedido em 2026-11-21).** Objetivos em
https://provetelab.org/projects.html#reconciling-phenotypic-evolution-with-metacommunity-theory:
(1) urbanização e paisagem adaptativa de traits de várias dimensões do nicho; (2) contribuição
relativa de ecologia e evolução para a divergência de traits; (3) variação intra e
interespecífica e distribuição das espécies em gradientes de urbanização, em várias paisagens.
O que já existe: `trait_flex()` (Lepš et al. 2011: turnover, variação intraespecífica e
covariação da média ponderada da comunidade entre sítios, com regressão no ambiente),
`trait_gradient()`, `population_shifts()`, `nested_variance()`, `maladaptation()`,
`persistence()`, `dispersal_site`, `kernels` e o dataset `anurans` (cobertura urbana, duas
cidades). Itens:
(i) **feito em 2026-11-27 (`trait_change()`, ver 2n).** Partição eco-evolutiva no tempo: decompor a mudança da média da comunidade entre passos de
uma simulação em sorting entre espécies, mudança dentro das espécies e covariância, e, como a
simulação guarda as médias genéticas, separar a parte genética da plástica. `trait_flex()` faz
a versão entre sítios; falta a temporal sobre `history`. Referência conferida no PDF: Ellner,
Geber & Hairston (2011, Ecology Letters 14: 603-614, doi:10.1111/j.1461-0248.2011.01616.x),
equação genótipo-fenótipo-ambiente (eqns 5 e 6): combina a abordagem de Hairston et al. (2005)
com a equação de Price em tempo contínuo e divide a mudança de uma resposta ecológica X em
evolução (Cov(m, z), mudança nas frequências de genótipos), mudança não herdável do trait
(E[Δz], plasticidade ou estrutura etária) e ambiente; estende a interações entre espécies.
Assume a "Population Mean Assumption" (X depende do trait só pela média). Na simulação, a
média genética e a fenotípica são conhecidas, então dá para calcular os três termos e
comparar com a versão retrospectiva (eqn 6), a que se aplica a dados de campo. Ainda não
verificados: Hairston et al. (2005), Price (1970, 1972) e Govaert et al. (2016). Objetivo 2.
(ii) artigo de gradiente de urbanização: sítios urbanos com menor variância ambiental e menor
conectividade (`dispersal_site`, `kernels`), com `evolution`, medindo maladaptação,
persistência e variância de traits ao longo do gradiente, para testar as hipóteses do projeto
(homogeneização e restrição da variação de traits; isolamento, menos fluxo gênico, fixação mais
rápida, maladaptação e extinção local). Ancorar só nos dados públicos de `anurans`; resultados
de manuscritos não publicados ficam fora. Objetivos 1 e 3. **Feito em 2026-11-29 (ver 2w).**
(iii) o item (i) do Bloco D (traits de indivíduos que afetam a dinâmica) serve ao objetivo 3;
a análise intra e interespecífica em várias paisagens já é coberta por `trait_flex()` (com
`city` em `env`), `trait_gradient()` e `nested_variance()`. **Fechado como coberto em 2026-11-29 (ver 2x); traits de indivíduos que afetam a dinâmica passam ao Bloco L.**
(iv) opcional: estudo de recuperação de gradientes de seleção de Lande & Arnold (1983)
[referência a conferir] a partir de indivíduos simulados, contra a paisagem adaptativa
simulada (ótimos e `sigma`). Depende do item (i) do Bloco D, porque hoje os indivíduos são
sorteados depois da simulação e não têm aptidão própria; no lado empírico, exige uma medida de
aptidão junto da morfometria. Objetivo 1. **Feito em 2026-11-29 sem o Bloco D (ver 2x).**

**Bloco L, motor individual (IBM), pedido em 2026-11-29 (fechado em 2026-12-02 na 0.15.0: (i) a (v) feitos; ver 2zb a 2zn; extensões depois da tag em 2zr e 2zs).** Item (i)
do Bloco D (traits de indivíduos que afetam a dinâmica) como motor separado e opcional, sem
mexer em `simulate_metacommunity()`. Razão científica: o artigo de replicação de Leibold et
al. (2019) e o Bloco H descartaram, uma a uma, as explicações do lado das populações para a
falta de dominância local (imigrantes fundidos à média, deriva e efeito fundador, G constante,
G dinâmica, locos, seleção mais forte); a explicação que sobra é a individual (imigrantes mal
adaptados removidos um a um, populações pequenas com menos variância), que o motor de
populações não testa. Plano: (i) `simulate_individuals()` (nome provisório): indivíduos com
vetor de traits e valor genético; prole com a média dos pais mais desvio de segregação G/2, ou
clonal; sobrevivência ou fecundidade pelo nicho gaussiano de `growth_rates()`; dispersão
individual pelos kernels existentes; recrutamento em loteria de microsítios, como o motor de
populações já faz; (ii) saída na classe `mc_sim`, com `history`, médias e variâncias genéticas
por população e retratos dos indivíduos em `record_steps`, para que `summary_stats()`,
`maladaptation()`, `persistence()`, `trait_change()` e `sample_individuals()` funcionem sem
mudança; (iii) validação com critérios fixados antes: no limite de muitos microsítios,
reproduzir o motor de populações com loteria; depois, os modelos individuais de Urban & De
Meester (2009) e Leibold et al. (2019), com a dominância local como alvo; (iv) R puro e
vetorizado, sem Rcpp (o pacote não tem `src/`); medir o custo e só reconsiderar código
compilado se os estudos ficarem inviáveis. Alternativa a avaliar antes de escrever o motor
(sugestão do usuário em 2026-11-29): reaproveitar pacotes MIT do CRAN em `Suggests`, o
`individual` (mrc-ide, 0.1.9, R6 e C++, tempo discreto, variáveis por indivíduo, processos e
eventos; feito para epidemiologia) e o `IBMPopSim` (1.1.0, tempo contínuo com eventos de
Poisson e interações por kernel, mas compila o modelo em C++ na máquina do usuário e importa
dplyr e readr); critério: um protótipo do caso de Leibold et al. (2019) em cada um, comparando
custo, encaixe com a saída `mc_sim` e peso de dependências com a versão em R puro; (v) ligar com o item (iv) do Bloco K (gradientes de
Lande & Arnold com aptidão individual realizada) e preencher as lacunas dos modelos
individuais no mapa de aninhamento. Estimativa: 800 a 1.200 linhas de R mais testes, três ou
quatro blocos de trabalho, com o núcleo para um subagente Fable. Custos: dois motores para
manter coerentes, mais API e documentação srr antes do CRAN (adia a 1.0.0 se entrar antes), e
uma exceção à frase de posicionamento "populações e genética quantitativa no tempo ecológico"
(o preprint em revisão não muda). Coerente com o posicionamento modular (Cabral et al. 2017)
por ser opcional e ter a mesma saída.

**Limitações do manuscrito fora do escopo.** A segunda (estrutura de estágios, restrições
metabólicas, paisagens que mudam em tempo geológico) não entra: o pacote fica no tempo
ecológico e em paisagens estáticas, e o gen3sis e o BioGEEM cobrem o tempo profundo (ver
"Visão" e o posicionamento modular).

**Bloco G, validação do `pcps.curve()`.** Estudo em `data-raw/validation_pcps_curve.R`, como
descrito na seção de métodos; só entra no pacote se tiver poder. Feito em 2026-12-29 (2zzzo):
não passou nos critérios e não entra. Bloco fechado.

**v1.0.0 (CRAN).** Depois do bloco A e da Fase 4, que são os que ainda mexem na API. Os blocos
C a H são estudos e artigos que podem seguir depois do CRAN, sem mudar assinaturas. O bloco I
muda o motor; se entrar antes do CRAN, adia a 1.0.0, e depois dele pode vir como função nova
sem quebrar `simulate_metacommunity()`. O bloco J (artigo-vitrine) entra antes da 1.0.0, depois do bloco A. O bloco L (IBM) segue o bloco K; se entrar antes do CRAN, adia a 1.0.0, como o I.

## Visão

O comdynamite deixa de ser só um simulador e passa a ser um hub de métodos que ligam
traits, filogenias, biogeografia e metacomunidades. A simulação continua no centro:
cada método do pacote pode ser testado com dados em que a verdade é conhecida.
Métodos publicados que nunca chegaram ao R, como os de Leibold et al. (2010) e
Peres-Neto et al. (2012), são pouco usados por isso e têm prioridade.

Para isso funcionar, o pacote precisa de uma estrutura de dados comum, dependências
leves (pacotes grandes em `Suggests`) e convenção de nomes (`simulate_*` para gerar,
e um prefixo a definir para analisar). O título e o `Description` mudaram na 0.6.0.

## Feito

| Item | O que entrou |
|---|---|
| Modelo | Thompson et al. (2020) com traits e competição filogenéticos; paisagens implícitas e em grade; permutações do toro; ambiente variável no tempo |
| Montagem por regras | `assemble_community()`: similaridade limitante, filtragem e neutra |
| Traits | `trait_ou()` (um ou vários ótimos) e `paint_regimes()`, no lugar de `traits_bm()` |
| Identidade | hex sticker (opção F1) e `data-raw/hex_sticker.R` |
| Site | pkgdown em https://provetelab.org/comdynamite/, com build automático no `main` |
| Simulador estático | `simulate_static()`, na versão de desenvolvimento |
| Vignettes | `comdynamite`, `phylogenetic-structure` e `evaluating-methods` |
| Documentação | `\value` e exemplos em todas as funções exportadas; `Description` atualizada |
| Desde a 0.6.1 | `pcps_test()`, toro retangular, `summary_stats()`, `run_scenarios()`, `equilibrium_check()`, saída longa, paralelismo opcional, nulo restrito por conjunto em `trait_partition()`, piloto de identificabilidade |

## v0.1.0: primeira versão citável (concluída em 2026-11-05)

CI em macOS, Windows e Linux; 100% de cobertura de linhas; `inst/CITATION` e
`CITATION.cff`; release no GitHub com DOI do Zenodo.

- [x] Submissão ao r-universe: `comdynamite` incluído em `packages.json`, no repositório
      `diogoprov/diogoprov.r-universe.dev`.
- [x] Build confirmado em https://diogoprov.r-universe.dev/comdynamite (0.6.1, OK em
      Linux, macOS, Windows e wasm); badge e instalação pelo r-universe no README.

## v0.2.0: validação e geradores estáticos

Objetivo: mostrar que a implementação reproduz o modelo publicado e ter uma linha de
base sem dinâmica.

- [x] `simulate_static()`: resposta gaussiana de Dray & Legendre (2008), usada também
      por Peres-Neto et al. (2012). Nessas fontes, `h` vem de U(0,5; 1), a abundância é
      o valor esperado e a incidência é binomial com probabilidade `y`, opções de
      `sampling`. As contagens de Poisson e `h` em U(0, 30), padrão no pcps-sim, vêm de
      Peres-Neto & Kembel (2015, Appendix A) e Duarte et al. (2016, Appendix S2). Duarte
      et al. atribuem o Poisson a 2012, mas ele não está no texto principal desse artigo.
- [x] Dois gradientes em `simulate_static()`: produto das respostas ao ambiente e ao
      espaço, como em `ScriptDemo.m`.
- [x] Gerador logístico do Appendix C (Ives & Helmus 2011), com os sete cenários de
      [E] e [S]: `simulate_logistic()` e `logistic_gradients()`.
- [x] Comparar com o `mcomsimr` nos mesmos parâmetros, levando em conta as diferenças
      de convenção (`sigma`, `alpha[j, k]`). Em `data-raw/validation_mcomsimr.R`: 16
      cenários (dispersão, competição, paisagem), 25 sítios, 12 espécies, 300 passos,
      ambiente constante e 200 réplicas por modelo. Nenhuma das 80 comparações de
      distribuição foi significativa (KS, FDR 5%), e as diferenças nas médias de alfa,
      gama e abundância total ficaram abaixo de 1%. Com extirpação de 0,02, nenhuma das 80
      foi significativa, mas alfa ficou 8% abaixo na grade com dispersão 0,001: nossos
      imigrantes são Poisson, como no código Julia dos autores, e o mcomsimr conserva os
      dispersores (alfa 1,75, contra 1,85 com multinomial e 1,85 no mcomsimr). Falta um
      ambiente que mude no tempo.
- [x] Reproduzir os padrões de Thompson et al. (2020), em
      `data-raw/validation_thompson.R` e `validation_thompson_cc.R`: 100 manchas, 50
      espécies, 2200 passos, 30 paisagens, 15 taxas de dispersão, 6 das 13 larguras de
      nicho, 4 tipos de competição. Os scripts seguem o código dos autores
      (Meta_com_framework v1.0, Zenodo 10.5281/zenodo.3708350), que difere do artigo em
      pontos que mudam o resultado: beta é gama/alfa, e não o gama − alfa da Tabela 1;
      manchas e tempos vazios não entram em alfa; o ambiente é convertido em postos,
      portanto uniforme em [0, 1]; dispersão começa em 0,00001, não 0,0001; a
      competição-colonização reduz os imigrantes à metade. Com isso, em dispersão 1e-5,
      stabilising dá alfa 4,6, gama 42 e beta 9,1 (σ = 0,5) e 6,6, 46 e 7,0 (σ = 10),
      próximos das Figuras 3c e 3d lidas a olho. H1, H2, H3, H5 e H6 aparecem.
- [x] H4 resolvido. A diferença anterior vinha do ambiente, não da definição de beta,
      que já era gama/alfa. A parte da competição aparece (beta espacial em 1e-5, σ = 0,5:
      equal 38,8, mixed 21,5, stabilising 9,1). A parte do nicho depende do cenário, como
      na Figura 4 deles: em stabilising, beta tem pico em σ = 0,215 (14,4 contra 7,0 em
      σ = 10); em mixed o pico é fraco, em σ = 0,5; em equal e dispersão baixa, beta cresce
      com o nicho (16,5, 38,8 e 43,1 em σ = 0,215, 0,5 e 10), por deriva. Nichos estreitos
      só elevam beta em equal a partir de dispersão perto de 0,02. O texto de H4 generaliza
      mais do que a figura mostra. A comparação com as figuras é visual, porque os valores
      publicados não estão em tabela.
- [x] `extirpation` em `simulate_metacommunity()` e `mc_dynamics()`. O cenário
      competição-colonização lembra as Figuras 3g e 3h: com σ = 0,5, gama sobe de 3,6 para
      cerca de 6 perto de dispersão 5e-4; com σ = 10, colapsa em uma espécie perto de 0,02.
- [x] Testes de propriedades com resultado analítico, em `test-analytic.R`: equilíbrios
      com uma e várias espécies, exclusão, fonte e sumidouro, fluxo pelo kernel.
- [x] Artigo "Validating the model of Thompson et al. (2020)" no site, com as divergências
      entre artigo e código, também resumidas no help de `simulate_metacommunity()`.

**Concluído quando:** houver um script em `data-raw/` que reproduza a comparação.

## Métodos de análise

- [x] `pcc_test()` e `phylo_eigenvectors()`: PCC de Peres-Neto & Kembel (2015), vindo do
      pcps-sim, com permutações restritas opcionais. Em `data-raw/validation_pcc.R`, as
      taxas de neither e environment batem com a Tabela 1 (erro tipo I do teste de
      espécies 0,049 e 0,040 contra 0,054 e 0,052). O poder (0,87 e 0,85 contra 0,945 e
      0,947) e o teste de espécies em phylogeny (0,20 e 0,19 contra 0,27 e 0,28) ficam
      abaixo, como esperado sem a árvore deles.
- [x] `pcps_test()`: PCPS de Duarte et al. (2016), com teste de toda a dissimilaridade e de
      cada eixo e `site_permutations`, que o pacote PCPS não tem. `torus_permutations()`
      aceita grade retangular, `symmetries` e `n_perm`. Estatísticas iguais às do PCPS 1.0.9
      (diferença 8e-15 em 20 comunidades) e p compatíveis. Em `data-raw/validation_pcps.R`,
      grade 10 x 10 sem relação real: livre rejeita 29-80% (`p_max` 3-24%), toro 4-7% com
      campos periódicos (`p_max` 1-4%) e 6-25% com bordas (`p_max` 1-10%). O PR ao PCPS
      fica para depois do aceite do manuscrito.
- [x] `phylo_beta_test()` e `phylo_beta()`: framework de beta diversidade filogenética do
      mesmo artigo (db-RDA sobre MPD entre comunidades), que não existia no pcps-sim. F e
      R2 iguais aos do `vegan::adonis2()`, e métrica igual a `picante::comdist()`. Em
      `data-raw/validation_phylo_beta.R`, com 1000 réplicas e o PCC nos mesmos dados, as
      taxas batem com a Tabela 1: neither .005 e .010 (.007, .008), environment .050 e
      .062 (.055, .050), phylogeny .033 e .056 (.035, .039), teste de espécies em
      phylogeny .16 e .19 (.167, .177). Poder .893 e .908 (.937, .939), R2 ajustado .083
      e .060 (.091, .064). O PCC teve poder de .888 e .856 nos mesmos dados, ao contrário
      do artigo, onde fica à frente (.945, .947), e um erro de .058 onde a outra rodada
      deu .068, o que mostra o ruído desses valores.
- [x] Heatmaps do artigo para visualizar os eixos de `scores`: `plot_phylo_beta()`, com `axis`.
- [x] `plot()` de `pcps_test()` com `clades` (pedido em 2026-11-10): os k clados mais
      profundos ou grupos dados por nome (famílias), em estrelas com envoltório e nome, como na
      Fig. 1 de Debastiani & Duarte (2014).
- [x] Validação do `pcps.curve()` do PCPS (pedido em 2026-11-10; feita em 2026-12-29, 2zzzo: não
      passou, não implementado). Debastiani &
      Duarte (2014) o descrevem com a linha 1:1 da curva PSR (Diniz-Filho et al. 2012) e um nulo
      que embaralha pontas, sem validação. Duarte et al. (2018, *Ecology* 99:385–398) o
      reformularam como curva NTDR, com nulo de traits simulados por BM na árvore real e
      composição fixa, mais a curva com filogenia em estrela. Na simulação deles, a curva
      observada nunca saiu do envelope do BM, com K médio de 0,02 a 1,57, e os próprios autores
      concluem que ela não mede o sinal do trait; ela só indica quando corrigir pela filogenia a
      regressão do CWM contra o ambiente. Ressalvas nossas (não testadas): o R² sobe
      mecanicamente com o número de eixos até 1 em n − 1, e o envelope é comparado eixo a eixo,
      sem teste global (faltaria uma estatística única, como a área entre as curvas). Estudo
      proposto, com verdade conhecida em `data-raw/validation_pcps_curve.R`: variar o sinal no
      trait (λ ou o ρ de Grafen) e na distribuição (λ dos ótimos em `species_traits()`) e medir
      erro tipo I e poder da curva com o nulo de 2014 e com o de 2018, e de uma estatística de
      área; comparar com a correção filogenética do CWM de Duarte et al. (2018) e com os testes
      de CWM de Peres-Neto et al. (2017) e Zelený (2018). Só implementar no pacote se tiver
      poder; senão, o resultado vai para o artigo `whole-tree`.
- [x] Registrado em `?phylo_beta`: a matriz de MPD não é sempre euclidiana, ao contrário do
      que o artigo afirma, e o pseudo-F não exige isso. A nota antiga de que o picante não traz
      as funções que o artigo anuncia não diz quais são: fica fora do texto até ser conferida.

## v0.3.0: fluxo de estudos de simulação (concluída em 2026-11-07)

Objetivo: reduzir o código que o usuário repete. As vignettes precisaram de laços e
funções escritos à mão, o que indica o que falta no pacote.

- [x] `run_scenarios()`: grades de cenários com réplicas pareadas por árvore e
      paisagem e semente por célula, com paralelismo por `future.apply` em `Suggests`.
- [x] `equilibrium_check()`: diagnóstico de equilíbrio. Com competição filogenética e dispersão alta, a
      exclusão regional continuou até 3000 passos, e hoje nada avisa o usuário.
- [x] Saída em formato longo a partir de `history`: `as.data.frame()`, e `as_tibble()` por cima.
- [x] Benchmark de `mc_dynamics()`, em `data-raw/benchmark_dynamics.R`: 0,7 s para 50
      espécies, 100 sítios e 2200 passos, ou cerca de 19 h por 100 mil simulações em um núcleo.
      O sorteio de números aleatórios (`rmultinom`, `rpois`, `rbinom`) toma cerca de 60% do
      tempo e já é C, então código compilado não traria ganho que justifique. O ABC paraleliza
      por simulação.
- [x] `summary_stats()`: as mesmas estatísticas para dados simulados e observados
      (alfa, beta, gama, ocupação, SAD, equitabilidade, SES MPD e MNTD, decaimento com
      a distância, relação entre traits e ambiente) e, com mais de um tempo, variação
      temporal, como o CV das abundâncias. Em Guzman et al. (2022), estatísticas
      temporais aumentaram o poder explicativo em até 59%, e a dispersão dependeu delas.
- [x] Piloto de identificabilidade, em `data-raw/pilot_identifiability.R`: 30 espécies, grade
      5 x 5, árvore e paisagem fixas, sem erro de detecção; critério combinado antes de rodar,
      R2 >= 0,5 e cobertura de 85% a 95%. Com 5000 simulações, nenhum parâmetro passou: R2 de
      0,8 a 0,98 em dispersão, competição e nicho, mas cobertura de 40% a 90%, que sobe com a
      tolerância. Na sensibilidade fora do plano, com 50 mil simulações e 500 aceitas (tolerância
      0,01), os três passam com um levantamento e com série: R2 0,98 e 0,99 (dispersão), 0,88 e
      0,90 (competição), 0,91 e 0,93 (nicho), cobertura 88% a 92%. A série só estreita o
      intervalo, de 0,13 para 0,10 da amplitude na dispersão. `lambda` não é recuperado
      (R2 <= 0,07). Decisão para o ABC: seguir, com pelo menos 500 aceitas, e dar a `lambda`
      uma estatística de sinal dos traits, que `summary_stats()` ainda não tem. Falta testar com
      árvore e paisagem variando, detecção imperfeita e modelo errado. Testado em
      2026-11-24 no bloco C: modelo errado em (ii) e (iii), árvore e paisagem variando com
      detecção imperfeita em (v) (ver 2d, 2e e 2g).

**Concluído quando:** as vignettes puderem ser reescritas com essas funções, com bem
menos código. A `phylogenetic-structure` mostra o desenho com `run_scenarios()`; os
resultados salvos não foram refeitos. As vignettes de avaliação de nulos usam laços de outro
tipo e não mudaram.

## v0.4.0: base do hub (concluída em 2026-11-07)

Objetivo: uma interface comum, para que simulação e métodos troquem dados entre si e
com outros pacotes. As versões seguintes dependem desta.

- [x] Estrutura de dados comum: `mc_data()` e `as_mc_data()`, com comunidade, árvore, traits,
      ambiente, coordenadas, áreas e série temporal, e checagem de nomes. As análises aceitam o
      objeto no primeiro argumento, e as simulações guardam a árvore.
- [x] Árvore e distribuições como entrada: `pool` (onde cada espécie pode ocorrer) e
      `initial` (estado inicial) em `simulate_metacommunity()` e `mc_dynamics()`; a árvore
      já entrava por `species_traits()`. Cobre gen3sis, modelos de SSE e reconstruções
      biogeográficas, sem leitor próprio: o formato de saída do gen3sis não foi conferido.
      Pool que muda no tempo (expansões de área) fica para quando houver uso.
- [x] `species_traits()` aceita traits vindos de fora (`optima`, `sigma`, `r_max`), por
      exemplo do mvMORPH; os demais traits saem iguais aos sorteados sem eles.
- [x] Registrar a história dos traits ao longo dos ramos: valores nos nós em `trait_bm()`,
      `species_traits()` (`nodes = TRUE`, sem mudar os outros valores com a mesma semente) e
      `trait_ou()`; `trait_mk()` para trait discreto (Mk), no formato simmap do phytools
      (conferido contra `phytools::sim.history()`); `tip_history_metrics()` com as métricas
      de Luza et al. (2021) como o código de `calc_tip_based_trait_evo()` as calcula (nós,
      não mudanças dentro dos ramos), mais `changes` e `time_since_change` em tempo contínuo.
      O Herodotools não foi instalado (depende do daee, fora do CRAN): a equivalência vem da
      leitura do código, não de uma comparação rodada. Taxas variando entre ramos (relaxed
      BM, BAMM) como modelo gerador ficam para depois.
- [x] Integração com o Herodotools (Nakamura et al. 2024): `as_herodotools()` (entradas com os
      nomes dos argumentos dele e as áreas ancestrais verdadeiras), `region_pool()` e
      `arrival_ages()`, artigo "Known biogeographic histories for Herodotools" e
      `data-raw/validation_herodotools.R` (Herodotools 2.0.1, instalado à parte: o rexpokit do
      BioGeoBEARS não compila neste macOS, usado o binário do CRAN). Resultados: com a história
      verdadeira no lugar dos mapas, as métricas por ponta são idênticas às de
      `tip_history_metrics()` em 30 de 30 histórias. Das pontas, a correlação de Spearman com a
      verdade cai com a taxa: estase 0,97 a 0,69, transições 0,68 a 0,38; as transições nos nós
      perdem as mudanças dentro dos ramos (1,81 contra 3,01 por ponta na taxa mais alta). Idade
      de chegada com áreas verdadeiras: 0,70 a 0,89; com áreas por ML (`ape::ace`): 0,24 a 0,58,
      porque um nó profundo errado muda a idade de um clado inteiro. Herodotools fora do
      `Suggests` por não estar no CRAN.

**Concluído quando:** um cenário simulado passar pelo Herodotools e recuperar a
história conhecida.

## v0.5.0: métodos de metacommunity phylogenetics

Objetivo: levar para o R os métodos que só existem em MATLAB. O código está nos
suplementos de Peres-Neto et al. (2012) e Leibold et al. (2010), e nenhum dos dois
métodos está em pacote de R.

Vem antes do ABC por decisão de 2026-11-06. O código está em
`~/Downloads/ECOL_93_175/` (Peres-Neto et al. 2012) e em
`~/Downloads/ele_1523_sm_datas2.doc` (Leibold et al. 2010), fora do repositório porque
os suplementos não trazem licença. As comparações usaram Octave 11.3, instalado nesta
máquina.

- [x] Peres-Neto et al. (2012): `phylo_vector()` e `trait_partition()`, conferidas no Octave e nas Tabelas 1
      a 4 do artigo.
- [x] Tabela 5 com `logistic_gradients()` (Apêndice C), em `data-raw/validation_table5.R`.
      Frações com os vetores que geraram os dados e rejeição de E e S pelo teste global de
      `phylo_vector()`: o padrão entre cenários se repete, e I, III e IV ficam mais perto. A
      razão de variância não bate (0,62 contra 0,39 a 0,94), e o cenário VII tem `b` maior.
      A diferença está no artigo de validação; para fechar, só perguntando aos autores.
- [x] Semiparciais de `trait_partition()`, do Apêndice A, com testes. O suplemento não
      tem código para elas, então a conferência foi feita contra regressões separadas.
- [x] `node_test()` roda nós em paralelo com `cores`. Medido em um núcleo, com 100 sítios e
      999 permutações: 0,5 min com 100 espécies, 1,7 com 300 e 3,9 com 600, linear nos nós.
      Não é lento, então `node_fit()` não foi vetorizado.
- [x] Leibold et al. (2010): `node_test()` e `node_contrasts()`. R2, R2 ajustado e F iguais
      ao MATLAB no Octave 11.3 (diferença abaixo de 1e-15), e os 13 contrastes de
      `CreateNodeContrasts` iguais. Em `data-raw/validation_node.R` (refeito na v0.5.2, com F), por nó, sites .053 e
      espécies .049 sob a nula dupla; p máximo .049 só com ambiente e .021 só com filogenia.
      Poder por nó .07, e ao menos um nó em 76% das réplicas, mas 24% sob a nula: é preciso
      corrigir para testes múltiplos. Os erros do original foram confirmados na leitura e
      corrigidos, com a diferença descrita em `?node_test`.
- [x] Semiparcial, FDR e eventos biogeográficos conforme o texto de Leibold et al. (2010).
      O MATLAB multiplica pelo módulo da inclinação e usa preditores brutos; o artigo
      divide e usa padronizados, e seguimos o artigo.
- [x] Codificação com comprimentos de ramo, na seção III do suplemento de Leibold et al.:
      `branch_lengths = TRUE`, conferida na Figura S2.
- [x] `plot_node_test()`: Figura 3 de Leibold et al. (2010), em filograma ou, para árvores
      muito grandes, leque, com os nomes das variáveis ao longo dos raios, com
      `ape::plot.phylo()`, sem dependência nova. O artigo não define a família do FDR:
      corrigimos preditores e eventos separadamente, o que está no help.
- [x] `plot_trait_partition()`: frações em barras, com negativas como zero (Legendre 2008).
      A tabela mantém os valores negativos.
- [x] `node_test()`: refúgios, 9999 permutações por padrão, permutação conjunta do artigo
      (`p_joint`, que rejeita 76% dos nós só com ambiente, contra 4,8% de `p_max`).
- [x] `daphniids`: dados de Leibold et al. (2010), refeitos da pesquisa pública da EPA.
- [x] Conferência de espécies por nome nas funções com árvore, traits ou contrastes.
- [x] Saíram `fourth_corner_test()` (fica no `ade4`) e `spatial_eigenvectors()` (fica no
      `adespatial`). `trait_partition()` cita ter Braak (2019) e o TraitEnvMLMWA para o
      teste de cada traço.
- [x] `plot_node_heatmap()`: nós por preditores com `semipartial`, como a Tabela S1.
- [x] Estilo tidyverse na entrada e na saída, com álgebra de matrizes por dentro: tibbles
      numéricos entram, `as.data.frame()` e `as_tibble()` saem. Permutações em paralelo com
      `future.apply`, em `Suggests`, sob o `plan()` do usuário; `node_test()` segue com `cores`.
- [x] Testar a tradução contra o MATLAB em dados fixos, antes de corrigir qualquer
      coisa: R e Octave concordam até 1e-13, e as divergências estão nos helps.
- [x] Artigo "Analysing clades and traits in a metacommunity", com dafinídeos e simulação.

Situação em 2026-11-06: marco fechado na 0.5.1. Sobra o estilo tidyverse e o Futureverse,
se ainda fizerem sentido.

**Concluído quando:** a tradução reproduzir os resultados do MATLAB e os testes
reproduzirem o erro tipo I publicado.

## v0.5.2: biogeografia em `node_test()` e auditoria

Objetivo: tirar a maior barreira de uso do método de Leibold et al. (2010), que é montar a
matriz de eventos, e revisar o pacote do ponto de vista de quem usa. Vem antes de v0.3.0 e
v0.6.0 por decisão de 2026-11-06.

- [x] `biogeography_matrix()`: matriz de eventos a partir da área de cada site ou de uma
      matriz 0/1 de sites por áreas. Pares de áreas definidos a priori são o caminho
      principal, como em Leibold et al. (2010) e Leibold & Chase (2018, cap. 9), que usam
      hipóteses publicadas. "Cada área contra as outras" fica como opção exploratória, com
      fora das áreas como 0 (script de 2022) ou como -1 (script de 2015), e aviso quando um
      lado tiver poucos sites. Os dois scripts estão em `legacy/` do af-frogs-climate-rarity.
      Sobrepor polígonos e grade fica para o usuário, com `sf::st_join()`, sem dependência
      nova. Reproduz os seis eventos de `daphniids` e a tabela de refúgios de 2022 (com 5 como 1).
- [x] `site_permutations` em `node_test()`: para eventos, cada linha move as áreas pelos
      sites. Em `data-raw/validation_events.R` (1000 réplicas, toro de 15 por 15, blocos de 25
      sites sem efeito, comunidade seguindo ambiente oculto autocorrelacionado), rejeição por
      nó a 5%: .451 com permutação livre e .048 com o toro; ao menos um nó em 89% e 26% das
      réplicas, sem correção. Só testado com toro.
- [x] Nulo restrito para paisagens com borda: `patch_permutations()` e `area_permutations`
      em `node_test()`. Nenhum método publicado cobre permutação exata, bordas, área
      irregular e variável binária, então é método próprio. Em
      `data-raw/validation_edges.R` (200 réplicas; quadrado, faixa e banda irregular; blocos,
      áreas em manchas e área contra as outras), rejeição por nó a 5% sem efeito: .030 a .063,
      contra .44 a .55 com permutação livre. Descartados no protótipo: curva de Hilbert com
      deslocamento cíclico (.16 a .19), rotação rígida (lenta; .06 a .12) e mancha única por
      lado (conservador em áreas com várias manchas, .02 a .03, e menos poder). Falta aplicar a
      dados reais. Feito em 2026-11-20 (bloco A, `data-raw/real_data_nulls.R`).
- [x] `plot_node_test()`: triângulos para eventos, como a Fig. 9.5 de Leibold & Chase
      (2018), além da cor.
- [x] Citar Leibold & Chase (2018) em `biogeography_matrix()`.
- [x] Auditoria do código com foco em experiência de uso, com dois revisores (2026-11-06).
      Corrigidos os erros que mudam resultados e as falhas silenciosas: F nos sorteios de
      `node_test()` (a estatística parcial do MATLAB dependia da escala), nós com clado
      ausente, espécies ausentes em `pcc_test()`, `phylo_beta_test()` e `trait_partition()`,
      `cores`, sites por nome, checagens em `R/checks.R` e `permutations` nos resultados.
- [x] `plot_trait_partition()`: barras sobrepostas, como a Fig. 1 de Desdevises et al. (2003).
- [x] Exemplos, README e vinhetas com `treeshapesim::sim_tree_shape()`. Testes seguem com
      `ape`. Os `.rds` das vinhetas foram refeitos: com a árvore nova, SES MPD fica em -1,3
      (era -1,7), e o toro rejeitou .08 e .07 (eram .035 e .050, com erro padrão .015).
- [x] Nota "Adapted from the MATLAB" em `node_test()`, `node_contrasts()`, `phylo_vector()` e
      `trait_partition()`. Ver a pendência sobre licença do código.
- [x] Barra de progresso com `purrr` e estimativa de tempo em sessões interativas, em
      `node_test()`, `pcc_test()`, `phylo_beta_test()`, `phylo_vector()` e `trait_partition()`.
      `purrr` entra em `Imports`.

Da auditoria, para antes da 1.0:

- [x] Descoberta: tabela de pergunta para função no README, página `?comdynamite`, novo Title
      e Description, artigo sobre preparar dados próprios e artigo de `pcc_test()` e
      `phylo_beta_test()`.
- [x] Nomes: `level` no lugar de `alpha` para significância, `n_perm` com padrão 999, `env` em
      `phylo_vector()`, `p_species`, `p_partial_max`, `r2_mean` em `pcc_test()` e `r2_adjusted`
      em `phylo_beta_test()`. `statistic` fica: é a estatística de cada teste, descrita na ajuda.
- [x] Métodos `summary()`, `plot()` e `as.data.frame()` para os resultados, em `R/methods.R`.
- [x] R2 de `node_test()` acima de 1 (herdado do original): aviso na ajuda e `r2_weighted`.
- [x] `site_permutations` em `trait_partition()`, e sites vazios com permutações restritas em
      `pcc_test()`, `phylo_beta_test()`, `phylo_vector()` e `trait_partition()`.
- [x] Baixa gravidade: ramos zero em `node_contrasts()`, nomes repetidos e heatmap só com NA,
      `logistic_gradients()` com poucos sites, `mc_dynamics()` com um site, `r2` NaN em
      `pcc_test()`, `n_draws`, erro dentro de `cores`, checagens do simulador.
- [x] Formas dos traits, na auditoria com Fable (2026-11-07): `alpha` alinhado por nome em
      `simulate_metacommunity()`, `as_traits()` para matriz e tibble, aviso de nomes inventados.

Situação em 2026-11-06: marco fechado na 0.5.2. O nulo com borda e a descoberta saíram na
0.6.0.

Opção, sem data: calanoides como segundo exemplo, se as espécies estiverem nas tabelas
públicas da EMAP. A topologia sairia da Fig. 9.5b, e os resultados do livro não foram
publicados em artigo, então seria exemplo novo, sem afirmar que reproduz o livro. O texto
do livro diz que os dafinídeos não mostram restrição biogeográfica, mas a Fig. 9.5a tem
vários triângulos: vale perguntar aos autores.

**Concluído quando:** a matriz dos refúgios e a dos dafinídeos saírem da função, o erro tipo
I dos eventos estiver medido com sites agregados no espaço e os achados da auditoria
estiverem resolvidos ou registrados aqui.

## v0.6.0: nulo com borda e descoberta (concluída em 2026-11-06)

`patch_permutations()`, `area_permutations` em `node_test()`, novo título e documentação por
pergunta. Os detalhes estão na seção da v0.5.2, onde os itens nasceram.

- [x] `patch_permutations()` com autocorrelação na escala da paisagem (bandas de 6, 12 e 25
      sites, 200 réplicas, sem efeito): rejeição de .022 a .060, contra .49 a .75 com
      permutação livre e .056 a .095 com o toro no quadrado. Conservador para área contra as
      outras (.022 a .039). Em `data-raw/validation_edges_scale.rds`.
- [x] Aplicado aos refúgios da Mata Atlântica, fora deste repositório (dados não publicados).
      Com células esparsas, o resultado depende muito de `gap`.
- [x] `patch_permutations()` não preserva a distância entre os lados do evento: resolvido em
      parte com `rigid_permutations()` (movimento rígido do evento inteiro; `independent` para
      lados distantes). Lados próximos: .022 a .048. Eventos que ocupam a extensão da paisagem
      ficam sem layouts ou, com `independent`, liberais (.06 a .09; .12 com autocorrelação longa).
      Não há nulo válido para lados distantes sem conhecer o alcance da autocorrelação.
      Em `data-raw/validation_rigid.R`. Registro do problema: com áreas fixas
      no quadrado 20 por 20: adjacentes .004 a .02; cantos opostos e metades .06 a .10 (.065 e
      .064 na minha conferência, 150 réplicas; .078 a .101 na auditoria, 60 réplicas). A
      validação sorteava as áreas, o que tira a média disso. Candidato: mover o conjunto de
      manchas de um evento junto, com deslocamento e rotação comuns.
- [x] Ramo fora de grade de `rigid_permutations()`: agora enumera rotações (passo que move o
      sítio mais distante em cerca de `gap`, de 4 a 360), reflexões e translações para cada
      sítio, sobre um raster com fechamento (buracos contam como dentro, a borda não), em vez
      de sortear movimentos; o conjunto de encaixes é fixo. Em `data-raw/validation_offgrid.R`
      (150 réplicas, 99 permutações): áreas adjacentes .047 e .059; dois blocos aleatórios em
      quatro paisagens .068 a .080, liberal; `patch_permutations()` .012 a .063; poder 23%
      contra 12%. Fica pendente: blocos aleatórios fora de grade acima de .07, e eventos
      grandes em grade com jitter são lentos (225 sítios em 750: 701 encaixes em 12 min).
      Nos refúgios, a parte grande tem um único encaixe, de forma determinística. Conferência
      independente (região em L, `data-raw/validation_nulls_check.R`): .070 e .087 fora de
      grade, contra .055 e .066 com `patch_permutations()`; grade esparsa .057 e .061.
- [x] Critério para `gap`: mediana da distância ao quarto sítio mais próximo (passo da grade
      cheia; espaçamento com sítios esparsos). `patch_permutations()` usa 1,5 vez isso (cantos
      com 25% a 40% da grade: .056 a .059, contra .15 a .17 com o padrão antigo; holdout .021
      a .059). `rigid_permutations()` usa o valor direto e não erra mais com poucos buracos
      (.055 a .061 com 40% a 80% dos sítios). Em `data-raw/validation_gap.R`. Cantos opostos
      esparsos e clusters seguem sem encaixes para o rígido.
- [x] Testes das frações `a` e `c` de `trait_partition()`. O MATLAB permuta ambiente e espaço
      com a mesma ordem de sítios e compara a própria fração (calcula o F parcial e não usa).
      Em vez de trocar a permutação, trocamos a estatística pela parcela do componente que o
      outro conjunto deixa (monótona no F parcial), o que mantém `site_permutations` e a
      permutação de espécies. No tuning (200 réplicas, grade 8 por 8) ela equivale ao
      Freedman-Lane e à permutação só de `env`; resultados do holdout (500 réplicas) em
      `data-raw/validation_fractions.R` e no artigo de validação. Limites registrados: com
      `env` estruturado em escalas fora de `space` o teste livre de `a` infla, e o toro
      segura; o toro é quase degenerado para `c`, porque mover os MEMs rigidamente quase não
      muda o espectro deles.
- [x] Teste da fração compartilhada `b` com `shared_null`: `"msr"` (Moran spectral
      randomization de `env` a partir de `coords`, via `adespatial::msr()` com a base de
      `dbmem()`) ou `"sites"` (`env` sozinho movido por `site_permutations`). Só testa se `env`
      estiver relacionado a `space` (`level`), como `envspace.test()`. p de sítios do MSR, p de
      espécies da permutação de traits já existente, `p_max` o maior; a permutação de espécies
      responde se o trait importa, não se a estrutura compartilhada é espúria, e o teste de
      `p_max` precisa dos dois (com trait oculto, o MSR sozinho rejeita 54%). Holdout com
      `env` estruturado e sem efeito: permutação livre de `env` .48, MSR .056, toro .11
      (liberal, sem explicação; fica como limite). Poder: 1.0 só ambiente, .43 com espaço
      agindo também, .28 com ambiente fraco. Referência verificada: Bauman et al. (2019,
      Oikos); Clappe et al. (2018) trata da partição com MSR, não do teste de `b`.
- [x] Nulo restrito para `c` em `trait_partition()`: `site_permutations` move `env` e `space`
      juntos, e mover MEMs de uma grade quase não muda o que explicam; no holdout o toro foi
      liberal para `c` com `env` forte. Candidato: mover só `env` nos testes de `a` e manter
      `c` com permutação livre, ou documentar `c` como descritivo com nulo restrito.
      Resultado (`data-raw/validation_fractions_null.R`): cada conjunto passa a se mover
      sozinho (`env` para `a`, `space` para `c`), o que segura o nível nos dois geradores
      (`a` .037 a .071 e `c` .030 a .080, contra .20 e .24 da permutação livre) e derruba a
      premissa de degenerescência (os MEMs movidos têm em média 30% da variância fora do span
      dos originais), mas o teste restrito de `c` só tem poder com campo no span de `space`
      (1.0; .25 a .28 com campo exponencial que `space` segura em parte, contra .98 livre),
      porque pergunta se esses mapas explicam mais do que os mesmos mapas em outro lugar da
      grade, não se o resíduo tem estrutura espacial.

## v0.6.3: base do hub (concluída em 2026-11-07)

Publica o marco v0.4.0: `mc_data()` já saíra na 0.6.2; entram traits vindos de fora em
`species_traits()`, `pool` e `initial` nas simulações, valores nos nós, `trait_mk()`,
`tip_history_metrics()` e a integração com o Herodotools (`as_herodotools()`,
`region_pool()`, `arrival_ages()`), além de `trait_k` em `summary_stats()` (marco do ABC). DOI da versão:
`10.5281/zenodo.24046171`.

## v0.6.2: fluxo de simulação, PCPS e estrutura comum (concluída em 2026-11-07)

Publica o marco v0.3.0 (`run_scenarios()`, `summary_stats()`, `equilibrium_check()`, saída
longa, benchmark e piloto de identificabilidade), `pcps_test()` com o toro retangular, as
pendências das etapas anteriores, o nulo restrito por conjunto em `trait_partition()` e o
primeiro item da v0.4.0, `mc_data()`. DOI da versão: `10.5281/zenodo.24044811`.

## v0.6.1: nulo rígido e testes das frações (concluída em 2026-11-07)

`rigid_permutations()`, enumeração fora de grade, critério para `gap`, testes das frações
`a`, `b` e `c` de `trait_partition()`, `plot_phylo_beta()`, métodos de resultados e os nomes
padronizados. Substitui a `v0.6.0` para citação: a tag `v0.6.0` traz as taxas antigas de
`patch_permutations()` e não teve release. O nulo restrito para `c` fechou depois, na
versão em desenvolvimento (item da v0.6.0).

## Inferência por ABC (concluída em 2026-11-12)

Publicada como 0.8.0 em 2026-11-12 (PR 84, tag `v0.8.0`), ao fechar o critério de conclusão com
`vignette("abc")`. Os itens em aberto abaixo seguem como trabalho futuro do bloco.

Objetivo: estimar parâmetros e comparar modelos a partir de dados observados. Depende do
piloto da v0.3.0, já feito, e da estrutura comum da v0.4.0.

- [x] Estatística de sinal filogenético dos traits em `summary_stats()`: `trait_k`, K de
      Blomberg, igual ao `picante::Kcalc()`. Piloto repetido (`pilot_identifiability_k*.rds`):
      com 5000 simulações, nada passa de novo (cobertura baixa); com 50 mil e tolerância 0,01,
      `lambda` passa por pouco, R2 0,53 e cobertura 90-91%, com intervalo de 61-63% da amplitude.
      Os outros três seguem como antes. Ressalva: o K é dos ótimos, que não se observam no
      campo; com um trait medido, a recuperação de `lambda` deve ser pior. Com 30 espécies o K
      é ruidoso; árvores maiores devem ajudar (não testado).

Ler antes de implementar: Guzman et al. (2022), lido em parte; mcfly (Duarte et al. 2023); CAMI (Ruffley et al.
2019), pacote de R com random forests e ABC para montagem de comunidades; van der Plas
et al. (2015). Definir o que o comdynamite acrescenta a esses trabalhos. Também com ABC ou
aprendizado de máquina sobre modelos de comunidade (levantados em 2026-11-23, busca dirigida,
não sistemática): ecolottery (Munoz et al. 2018, doi:10.1111/2041-210x.12918; neutro com
imigração filtrada, espacialmente implícito), MESS (Overcast et al. 2021,
doi:10.1111/1755-0998.13514) e ibiogen (Overcast et al. 2023, doi:10.1111/mec.16958),
com abundâncias, diversidade genética molecular, traits e filogenia num modelo de ilha. Nenhum
junta espaço explícito, genética quantitativa por população em tempo ecológico e ABC-RF com
recuperação, cobertura, validação cruzada espacial e PPC.

Pontarp et al. (2019), lido com o Appendix S4: propõem um ciclo
de construir o modelo, analisá-lo sem dados, estimar parâmetros e avaliar. O caso de
estudo usa ABC por rejeição com 14 mil simulações por modelo, distância euclidiana entre
estatísticas (riqueza, abundância, distribuição de traits, NRI, NTI) escaladas pelo desvio
padrão, priors amplos e dois modelos, escolhidos pela razão de aceitação, tudo em dados
simulados e só com a comunidade final. O limiar sai do gráfico das distâncias e de uma
análise de sensibilidade; vale copiar esse passo, mas ele muda entre os trechos (1 na
Fig. 5, 3 e 5 no apêndice). O que levar para cá:

- Se um processo não é recuperado em dados simulados, não deve ser inferido em dados
  reais. É o papel do piloto da v0.3.0 e da recuperação abaixo.
- Traits e filogenia juntos separaram processos com sinais parecidos, então
  `summary_stats()` deve cobrir os dois.
- O modelo errado deu estimativas aparentemente boas, com a largura de nicho
  superestimada. Uma boa estimativa não valida o modelo: daí os PPCs.
- Eles não selecionaram estatísticas e citam Prangle et al. (2014) para isso. A razão de
  aceitação depende do limiar e das estatísticas (Robert et al. 2011), então preferir
  `abcrf` e medir o erro de classificação em dados simulados.
- O que o comdynamite acrescenta: espaço com muitos sítios, pacote em R (o código deles
  é MATLAB), cobertura dos posteriores e checagem do modelo, que o caso de estudo não faz.

- [x] Tabela de referência: `abc_table()` (2026-11-11) sorteia parâmetros de priors uniformes
      e simula com a árvore, o ambiente e as coordenadas observados.
- [x] Detecção imperfeita na tabela de referência: `observe_detection()` (2026-11-11), com
      contagens binomiais por indivíduo e visita (Royle & Nichols 2003; Royle 2004). Em
      `data-raw/abc_detection.R` (desenho da recuperação, 20 mil simulações, três visitas,
      detecção log-uniforme entre 0,02 e 0,5, maior contagem; 9 min de simulação e 3 de
      florestas): com a detecção na tabela, R2 de 0,97 (`log_dispersal`), 0,84 (`inter_max`),
      0,91 (`sigma_mean`) e 0,45 (`lambda`), contra 0,985; 0,89; 0,92 e 0,55 com detecção
      perfeita, e `lambda` cai abaixo do critério. A própria detecção foi recuperada (R2 0,98),
      sobretudo pela abundância total; ressalva: no modelo a capacidade de suporte é fixa, então
      a abundância registrada informa a detecção diretamente; com capacidade desconhecida as
      duas se confundem (não testado). Ignorando a detecção (tabela de detecção perfeita
      aplicada aos mesmos dados), `sigma_mean` ficou enviesado em -0,36 da amplitude do prior,
      com R2 negativo e cobertura de 0,60, e `log_dispersal` caiu para R2 0,49 com viés de
      -0,11; `inter_max` e `lambda` pouco mudaram. As coberturas com a detecção na tabela
      ficaram de 0,93 a 0,985, conservadoras como antes.
- [x] Capacidade de suporte como parâmetro, para saber se a detecção continua identificável
      quando a escala da abundância é desconhecida (2026-11-11). Em
      `data-raw/abc_capacity.R` (como `abc_detection.R`, mais `log_capacity` entre -1 e 1, que
      divide os coeficientes de competição e multiplica as abundâncias de equilíbrio por 0,1 a
      10; 20 mil simulações; 8 min de simulação e 1 de florestas): o produto detecção ×
      capacidade foi recuperado com R2 0,985 e intervalo de 0,12 da amplitude, mas cada um
      separadamente só em parte: detecção com R2 0,60 (0,98 com capacidade fixa) e intervalo
      de 0,66 da amplitude, capacidade com R2 0,79, e correlação de -0,92 entre os erros das
      duas. Ambas ainda passam no critério (coberturas de 0,92 e 0,915). Os outros parâmetros
      perderam um pouco: R2 de 0,95 (`log_dispersal`), 0,76 (`inter_max`), 0,81
      (`sigma_mean`) e 0,57 (`lambda`). Conclusão: o que separa as duas, em parte, parece vir
      das estatísticas temporais e da equitabilidade (`turnover`, `cv_site`, `evenness` entre
      as mais importantes), já que a estocasticidade demográfica depende da escala da
      abundância; com um levantamento só, a separação deve piorar (não testado). Em dados
      reais, informação externa sobre a detecção (visitas repetidas com contagens por visita,
      ou um prior informativo) deve ajudar mais que o próprio ABC.
- [x] Estimação com `abcrf` (Raynal et al. 2019), em `Suggests`: `abc_fit()`, `predict()` e
      `abc_importance()` (2026-11-11). Random forests lidam bem com muitas estatísticas
      correlacionadas e ordenam a importância delas.
- [x] Escolha de modelos com `abcrf::abcrf()` (Pudlo et al. 2015) e erro de classificação
      out-of-bag: `abc_choose()` (2026-11-11). `abc` (Csilléry et al. 2012) só se a
      comparação com rejeição for útil. Em `data-raw/abc_model_choice.R`,
      competição filogenética contra nenhuma competição (10 mil simulações por modelo, mesmo
      desenho da recuperação): erro out-of-bag de 0,037 com a série e 0,039 só com o
      levantamento; em 100 pseudo-observações por modelo, acerto de 95% (competição) e 99–100%
      (sem competição), probabilidade posterior média de 0,95–0,98. O erro se concentra em
      competição tomada por neutra; nossa interpretação, não testada, é que vem dos sorteios
      com `inter_max` perto de 0, onde os modelos coincidem.
- [x] Custo, medido em `data-raw/benchmark_dynamics.R`: 0,7 s para 50 espécies, 100 sítios
      e 2200 passos, como em Guzman et al. (2022), ou cerca de 19 h por 100 mil simulações em
      um núcleo; a grade 5 x 5 do piloto levou 1,1 min por 5200 simulações em 6 núcleos.
- [x] Recuperação em dados simulados com parâmetros conhecidos: viés e cobertura
      (`abc_recovery()`, 2026-11-11). `data-raw/abc_recovery.R` repete o desenho do piloto
      grande (50 mil simulações, 200 pseudo-observações, 500 árvores; 102 min de simulação
      em 6 núcleos, 5 min de florestas; a tabela fica no rds). Com a série, R2 de 0,985
      (`log_dispersal`), 0,89 (`inter_max`), 0,92 (`sigma_mean`) e 0,55 (`lambda`), quase o
      mesmo da rejeição com tolerância 0,01 (0,98; 0,90; 0,93; 0,53). A cobertura do
      intervalo de 90% foi de 0,90–0,975: calibrada para `inter_max` e `lambda`, que passam
      no critério, e conservadora para `log_dispersal` (0,955) e `sigma_mean` (0,975), que
      falham só por cobrir demais, com intervalos mais largos que os da rejeição (0,16 contra
      0,11 e 0,31 contra 0,23 da amplitude). A rejeição com tolerância 0,01 cobriu 0,88–0,905.
      Conclusão: o ABCrf não estima melhor que a rejeição bem ajustada neste desenho; a
      vantagem é dispensar a escolha da tolerância, que no piloto mudava a cobertura de 0,64
      (0,002) para 0,90 (0,01), e nunca dar intervalos estreitos demais. `lambda` continua no
      limite (R2 0,55) e vem quase só do K de Blomberg dos ótimos (importância 0,54), com a
      mesma ressalva do piloto.

Avaliação do modelo, sempre em conjunto com a inferência:

- [x] Posterior predictive checks, com estatísticas que não entraram no ajuste: `abc_ppc()`
      (2026-11-11). No mesmo script, o modelo de competição ajustado ao levantamento
      e checado nas quatro estatísticas temporais quase não detectou o modelo errado:
      pseudo-observações sem competição foram marcadas em 5% (Bonferroni) e as com competição
      em 0%. O teste foi fraco por desenho: o modelo de competição contém o neutro
      (`inter_max` = 0), então não estava mal especificado. Falta um caso de especificação
      errada de fato, como dados com filtragem ambiental forte ajustados sem ela.
- [x] LOO sobre a tabela de referência: substituído por `abc_recovery()`, que deixa
      pseudo-observações fora e mede R2, viés e cobertura, e pelo erro out-of-bag de
      `abc_choose()`; `cv4abc()`, `cv4postpr()` e `gfit()` do `abc` não acrescentam ao que as
      florestas já dão (decidido em 2026-11-11).
- [x] K-fold por sítios ou blocos espaciais (`spatial_folds()`, `fold_summarise()`, `abc_cv()`,
      2026-11-11): ajustar com parte dos sítios e prever as estatísticas dos demais. Blocos
      deveriam evitar que a autocorrelação espacial infle o acerto. Em `data-raw/abc_cv.R`
      (desenho da recuperação, 10 mil simulações, 5 folds de 5 sítios, 100 conjuntos por
      caso; 11 min de simulação e 7 de florestas): com o modelo certo, cobertura do intervalo
      preditivo de 90% de 0,96 com blocos e com folds aleatórios, conservadora como na
      recuperação, e 1,7% de p < 0,05. Com o modelo errado (espécies seguindo um ambiente
      escondido e autocorrelacionado), a rejeição média foi quase igual (10,4% com blocos,
      10,2% aleatórios). Blocos detectaram mais em `evenness_regional` (17% contra 8%),
      `decay` (45% contra 40%) e `sad_sd` (11% contra 7%), e menos em `trait_env` (70%
      contra 87%), que detecta o erro já pelo ambiente medido. Conclusão: neste desenho
      a vantagem esperada dos blocos não apareceu; uma explicação possível, não testada, é
      que a grade de 25 sítios é um toro e os blocos de 5 sítios ficam vizinhos de todos os
      lados. Falta repetir com paisagem maior e sem toro antes de recomendar blocos. Repetido em
      2026-11-24 (bloco C, item iv; ver 2f): com 100 sítios sem toro, +1,9 pp, abaixo do
      critério de 3 pp.
- [x] Diagnóstico de Pareto k dos pesos de importância, para saber quando a posterior
      ponderada depende de poucas simulações: `abc_diagnose()` (2026-11-11), com
      `posterior::pareto_diags()` em vez de `loo::psis()`, o tamanho efetivo de amostra dos
      pesos e as estatísticas fora dos 99% centrais da tabela. Em `data-raw/abc_diagnose.R`
      (tabela da recuperação, 200 pseudo-observações do modelo certo e 100 do modelo sem
      competição; 5 min): no modelo certo, o tamanho efetivo foi de 141–245 e o k-hat passou
      do limiar em 0–4% dos casos, sem relação com o erro (Spearman de -0,11 a 0,24 para o
      k-hat e de 0,02 a 0,15 para o tamanho efetivo) nem com a cobertura. Com dados do outro
      modelo, o tamanho efetivo caiu para 75–153 e as estatísticas fora da tabela subiram de
      0,17 para 1,27 por observação. Conclusão: os pesos das florestas não são razões de
      importância, e o k-hat não serve como medida de confiança das estimativas; tamanho
      efetivo baixo e estatísticas fora da tabela servem como aviso de que a observação não
      se parece com as simulações. A cobertura zero de `inter_max` nos dados sem competição
      vem do verdadeiro valor estar no limite do prior (0), não de erro de ajuste.
- [ ] PSIS-LOO padrão (Vehtari et al. 2017) precisa de log-verossimilhança por observação,
      que o ABC não dá. Avaliar likelihood sintética (Wood 2010) por sítio ou por
      estatística, que daria esse termo de forma aproximada.

Limites a deixar claros: um bom ajuste não prova o mecanismo, e dados de um único
levantamento podem não informar a dispersão.

Estado em 2026-11-11: as funções estão prontas (PRs #77, #78, #80, #81 e #82): `abc_table()`,
`observe_detection()`, `abc_fit()`, `predict()`, `abc_importance()`, `abc_recovery()`,
`abc_choose()`, `abc_ppc()`, `spatial_folds()`, `fold_summarise()`, `abc_cv()` e
`abc_diagnose()`. Falta, para fechar o bloco:

- [x] Vignette com dados reais, do ajuste à avaliação: `vignette("abc")`, com os anuros de 40
      poças urbanas em duas cidades (`anurans`), pools regionais do GBIF e filtro urbano (PR 84).
- [x] PPC com um modelo de fato mal especificado (por exemplo, filtragem ambiental forte
      nos dados e ajuste sem ela), já que o teste com o modelo neutro foi fraco por desenho
      (2026-11-24, ver 2d: poder de 23% a 39% no MPD).
- [x] Repetir a validação cruzada por blocos numa paisagem maior e sem toro (2026-11-24, ver 2f:
      ganho de 1,9 pp, abaixo do critério).
- [x] Desempenho com árvore e paisagem variando entre simulações (2026-11-24, ver 2g: só `lambda`
      perde).
- [x] Filtro urbano conservado na filogenia nos anuros: tolerância como trait evoluído na
      árvore (por exemplo, `lambda` próprio) em vez de limiares sorteados ao acaso. Na
      `vignette("abc")`, o modelo escolhido (competição filogenética, 0,994) não reproduz o MPD
      observado, que fica entre aleatório e agrupado (PPC p = 0,004 e 0,028; cobertura 0,25 na
      validação por blocos). Comparar os três modelos (competição, filtro conservado, os dois)
      e ver se a falha some; serve também como o PPC com modelo mal especificado acima.
      Feito em 2026-11-24 (ver 2d): a falha do MPD não some.
- [x] Colonização limitada a partir do pool regional (a maioria das espécies rara), a outra
      explicação da riqueza baixa que hoje só a competição consegue gerar (2026-11-24, ver 2e).
- [x] DOI de download do GBIF para os pools de `anurans` (2026-11-25, 10.15468/dl.g4gz8u;
      `data-raw/anurans_pool/06_download.R`; ver 2i).

**Concluído quando:** uma vignette levar dados reais do ajuste à avaliação, com
cobertura medida em dados simulados.

## v0.7.0: evolução de traits e modelos nulos (concluída em 2026-11-10)

Publicada como 0.7.0 em 2026-11-10 (PR 69, tag `v0.7.0`), com todos os itens concluídos e
mergeados (PRs 30–67). Entre eles estão o PR B do DAMOCLES (PR 56), as opções novas de
`population_shifts()` (PR 53), o modelo Stan de `trait_gradient_bayes()` (PR 64), os efeitos
de fundador (PR 65) e o artigo de taxas por ramo (`vignettes/articles/rates-assembly.Rmd`,
PR 67), escrito como estudo de recuperação. O teste causal (montagem → taxas de evolução de
traits) fica para o bloco eco-evolutivo. DOI da versão: `10.5281/zenodo.24097553`.

Objetivo: ampliar os modelos de traits e os nulos com dinâmica histórica, chamando os
pacotes de referência em vez de reimplementá-los.

- [x] Mais opções de evolução de traits, multivariadas e com covariância entre traits,
      pelo mvMORPH (Clavel et al. 2015).
      Covariância entre traits feita em `trait_ou()` e `rate_matrix()`, conferida contra o
      mvMORPH (item "Funções que usam traits" abaixo).
- [x] Taxas que variam entre ramos como modelo gerador. Avaliação da literatura (2026-11-07):
      um gerador com a verdade conhecida, não um método de inferência; RRphylo, phytools,
      motmot, bifrost e corHMM são GPL e só entram em `Suggests` ou `data-raw`. O RRphylo não
      tem modelo discreto (aceita estados codificados como números, tratados como contínuos).
      BayesTraits e RevBayes adiados (binários externos; licença do BayesTraits não
      declarada); BAMM sem manutenção desde 2017.
      `trait_rates()`: modos `"shift"` (mudanças herdadas ou só no ramo), `"gbm"` (log da taxa
      por BM) e `"iid"` (lognormal por ramo), com os valores nos nós e as taxas por ramo.
      `trait_mk()`: `alpha`/`edge_rates` (Γ por ramo, como `fitgammaMk`) e `rate_classes`
      (classes ocultas, como corHMM). Validação em `data-raw/validation_rates.R`.
      `shift_rate` (mudanças por processo de Poisson ao longo dos ramos, como no prior do
      BAMM) e `relative = FALSE` (cada regime com taxa própria, como no BAMM e no bifrost).
      Validação com o BAMM 2.5.0 em `data-raw/validation_bamm.R` (binário local, GPL, só
      executado): Spearman 0,51 entre taxa média posterior e verdadeira por ramo; probabilidade
      marginal de mudança 0,18 nos ramos com mudança verdadeira contra 0,02 nos demais.
- [x] Vignette tutorial `branch-rates` (decidido em 2026-11-08 separar tutorial e artigo):
      os três geradores (`trait_rates()`, `history_rates()`, `turnover_rates()` e
      `food_web_rates()`) e a recuperação, pré-computada em `data-raw/vignette_rates.R`: o
      RRphylo segue a mudança realizada (rho 0,35–0,37) mas não a taxa verdadeira (0,06–0,08;
      teto 0,24–0,35); o BM com regimes do mvMORPH recupera a razão entre taxas (medianas 1,02,
      2,12 e 5,46 para 1, 2 e 5); a taxa do RRphylo nas pontas acompanha pouco a troca de
      parceiros (rho mediano 0,10).
- [x] Artigo (vignette) sobre taxas por ramo. Citar obrigatoriamente Hubert et al. (2015),
      modelos de especiação em metacomunidades, e Januario et al. (2025), persistência
      metapopulacional contra taxas de especiação nas pontas (sinal filogenético, mas sem
      relação com a especiação). Ponte: os dois tratam de taxas de diversificação; aqui as
      taxas são de evolução de traits, e a pergunta análoga é se a dinâmica da metacomunidade
      deixa rastro nas taxas estimadas por ramo. Para o papel da montagem de metacomunidades
      na evolução de traits, citar também Leibold et al. (2022), evolução e montagem de
      comunidades através de escalas espaciais, e McPeek (2017), *Evolutionary Community
      Ecology*. Notas de leitura e cenários de simulação em `dev/notas-artigo-taxas.md`.
      Incluir os resultados da validação e o limite de identificabilidade (uma realização por
      ramo).
      Feito em 2026-11-09: `vignettes/articles/rates-assembly.Rmd`, artigo do pkgdown, como
      estudo de recuperação (sinais plantados, não emergentes), com resumos em
      `data-raw/vignette_rates_assembly.R`. Resultados: identificabilidade das taxas por ramo;
      rastro fraco da troca de parceiros nas taxas entre espécies (rho 0,03–0,17); sinal claro
      entre populações; compensação nas estatísticas T com o nulo restrito à espécie;
      identificabilidade de c governada pela largura do kernel; poder do teste de Januario et
      al. (2025).
- [x] Ponte Leibold–Januario como eixo do artigo (detalhes em `dev/notas-artigo-taxas.md`).
      Leibold et al. (2022) apontam que os modelos macroecológicos não incorporam quanto a
      adaptação local e a montagem alteram especiação e extinção e, por elas, as filogenias.
      Januario et al. (2025) testaram uma versão disso, a persistência metapopulacional
      contra a taxa de especiação nas pontas, e acharam desacoplamento. Leibold et al. (2019)
      e Urban et al. (2020) dão mecanismos para esse desacoplamento: efeitos de prioridade
      mediados pela evolução tornam as espécies equivalentes na escala regional (neutralidade
      regional) e a evolução em geral amortece os padrões espaciais (85% dos estudos
      revisados por Urban et al.). Hipótese de trabalho (interpretação nossa): a dinâmica
      local deixa pouco rastro nas taxas entre espécies porque a divergência adaptativa fica
      entre populações, não entre espécies. O comdynamite pode testar isso com verdade
      conhecida: metacomunidade → história por linhagem (`history_rates()`) → taxas por ramo e
      traits (`trait_rates()`) → montagem → estimadores de taxa por ramo, com traits de
      indivíduos e populações (estatísticas T) para separar a escala intraespecífica da
      interespecífica. Cenários: frequência de extinção de manchas e dispersão (os dois eixos
      da Fig. 5 de Leibold et al. 2019), autocorrelação espacial do ambiente, ordem de
      chegada, as três taxas relativas da Fig. 1 de Leibold et al. (2022). Cuidado: Leibold et
      al. e Urban et al. falam de escala ecológica; Januario et al. de taxas de especiação, e
      nós de taxas de evolução de traits. O artigo deve dizer isso.
      Experimentos em `data-raw/bridge_experiments.R`, `bridge_narrow.R`,
      `bridge_bootstrap.R`, `januario_power.R` e `januario_essim.R` (notas em
      `dev/notas-januario.md`). Com clados completamente amostrados (eles usaram 189 espécies esparsas de uma
      árvore grande, não testado aqui), o PGLS de log DR sobre persistência rejeita no nível do seu
      tamanho (0,04–0,10) mesmo com elo causal forte, enquanto o ES-sim (Harvey & Rabosky 2018)
      sobre τ detecta 0,59, 0,89 e 0,98 para b = 0,25, 0,5 e 1, com tamanho 0,015.
- [x] `food_web_dynamics()`: modelo eco-evolutivo de três níveis tróficos do capítulo 3 de
      McPeek (2017), eq. 3.7–3.17 e 3.20–3.21, reimplementado das equações publicadas (o
      código MATLAB do autor não tem licença declarada; em novembro de 2026 estava fora do ar em
      enallagma.com e não arquivado, então a validação é contra o livro). Abundâncias e
      médias dos traits integradas juntas por RK4 de passo fixo em R base; gradientes de
      seleção por diferenças centrais, o que permite as três formas de coeficiente de ataque
      (gaussiana, logística, Michaelis-Menten) e a omnivoria sem derivadas à mão. Níveis
      ausentes e introduções em tempos dados (`introductions`), para testar a previsão de
      que a evolução dispara após uma invasão e desacelera até o equilíbrio e que o predador
      enfraquece a seleção sobre o recurso; a saída guarda os gradientes e |dz/dt| por nível,
      para virar taxa por linhagem. Validação em `data-raw/validation_food_web.R` (fig. 3.2,
      3.3 e 3.11). Duas leituras da eq. 3.20 documentadas na ajuda: o termo de perda do
      recurso para o predador sem `w`, e `m` como função dos traits do consumidor e do
      predador (box 3.1).
      Conferência equação a equação (subagente, nov. 2026): gradientes numéricos iguais aos
      analíticos da eq. 3.20 (diferença relativa ≤ 2e-7); Fig. 3.2 e painel A da Fig. 3.11
      reproduzidos quase exatamente. Discrepâncias atribuídas ao livro: legenda da Fig. 3.11
      com z̃c_R = 20 nos painéis A–D (o recurso sozinho fica em 12) e painel E (logístico)
      irreprodutível com os parâmetros da legenda (o consumidor não persiste no traço
      plotado). Corrigido δ = 0,02 nos painéis I–L na validação. Contra o código MATLAB dos
      modelos recurso–consumidor do suplemento de McPeek (2017, *Am Nat*): funções de aptidão
      e gradientes idênticos e trajetórias da Fig. 3.2 a 1e-4 do `ode45` do autor; sem
      predador nesse código. Acrescentado `trait_floor` (piso dos traços em zero, como no
      código do autor; padrão com Michaelis-Menten).
      `food_web_rates()` traduz as taxas por nível em `edge_rates` para `trait_rates()`
      (cenário 4 das notas), na janela final dos ramos terminais, como `turnover_rates()`.
      Falta: várias espécies por nível (cap. 5).
- [x] Função que traduz a história ao longo da árvore em taxas por ramo: `history_rates()`,
      com taxa por estado (`"state"`, como O'Meara et al. 2006), explosão após cada mudança
      que decai exponencialmente (`"burst"`, cenários 1 e 2 das notas) e dependência do número
      de linhagens no mesmo estado (`"sympatry"`, o DDexp com geografia de Drury et al.
      2016); `trait_rates(edge_rates = )` recebe as taxas. `"sympatry"` validado contra o
      RPANDA em `data-raw/validation_sympatry.R`: matrizes de covariância iguais às do DDexp
      com geografia (diferença máxima 3e-15) e r recuperado por `fit_t_comp()` (média -0,30
      para -0,3 verdadeiro, 0,005 para 0). `CreateGeoObject()` falha em mapas sem mudança de
      região (bug do RPANDA, objeto `old.Dist`); essas histórias são sorteadas de novo.
      Ligação com `simulate_metacommunity()` (cenário 5): `partner_turnover()` conta entradas
      e saídas de parceiros por sítio e passo, e `turnover_rates()` as converte em taxas nos
      ramos terminais, na janela `window` do fim de cada ramo (a simulação roda em tempo
      ecológico só entre as pontas). Falta o cenário 8 (mudanças de taxa por Poisson
      concentradas em eventos de reembaralhamento e compartilhadas entre linhagens simpátricas).
- [x] Indivíduos a partir das simulações (variação intraespecífica e adaptação local por sítio)
      e estatísticas T de Violle et al. (2012) via `cati::Tstats()` em `Suggests` (cenário 10
      das notas). `sample_individuals()` sorteia n indivíduos por população (ou Binomial(N,
      `fraction`)) com trait = ótimo da espécie + fração `local_adaptation` da distância ao
      ambiente do sítio + desvio da população (`population_sd`) + ruído individual
      (`intraspecific_sd`). `tstats()` calcula as três razões em R base (sem nulos, para
      estudos com muitas réplicas) ou via `cati::Tstats()` (nulos); os valores observados
      batem. O cati casa nomes de sítio por regex (`site1` pega `site10`): os sítios vão com
      rótulos de largura fixa e voltam com o nome original. `data-raw/demo_tstats.R`: a
      adaptação local sobe T_IP.IC (0,02 → 1,0) e baixa T_IC.IR e T_PC.PR (0,54 e 0,89 → <0,01).
      Isso contraria a previsão do cenário 10 (T_IP.IC cair): adaptação ao ambiente do sítio
      torna as espécies co-ocorrentes parecidas; T_IP.IC só cai com divergência entre
      co-ocorrentes (deslocamento de caráter).
      Segunda rodada: deslocamento de caráter em `sample_individuals(displacement = ,
      displacement_width = )`, equilíbrio entre seleção em direção à média local e repulsão
      por um núcleo gaussiano de competição ponderado pela abundância dos competidores; nulos
      em R base em `tstats()` (os três de Taudiere & Violle 2016, com SES e p-valor), de modo
      que o cati só serve para conferir. O nulo de T_IP.IC do cati junta permutações de
      sítios diferentes (a permutação i do sítio s usa indivíduos de outro sítio), então os
      SES de T_IP.IC do cati estão errados. Demo: o deslocamento baixa T_IP.IC e sobe T_PC.PR
      e contrabalança a adaptação local (h = 0,9: T_IP.IC 0,61 → 0,011 e T_PC.PR 0,010 → 0,59
      com `displacement = 10`). O SES de T_IP.IC já é muito negativo sem deslocamento: o nulo
      testa se as populações do sítio diferem, não se divergiram. Falta: vários traits por
      indivíduo (agora que `assemble_community()` tem vários traits), traits de indivíduos que
      afetam a dinâmica (hoje são sorteados depois) e cruzar com dispersão e extinção de
      manchas (cenário 9) para a ponte Leibold–Januario.
      Terceira rodada (identificabilidade): `tstats(null_ip = "species")` troca as médias das
      populações entre populações da mesma espécie (SES ≈ 0 sem processo, > 0 com
      convergência, < 0 com divergência; conservador com n desigual, nunca anticonservador;
      trocar populações inteiras testaria a filtragem de abundâncias e deu 22% de rejeição sob
      H0). `population_shifts()` ajusta h e c juntos (regressão dentro de espécie no ambiente
      e no empurrão previsto pelos competidores, metades sorteadas contra o erro amostral, w
      por perfil refinado com `optimize()`). Piloto ABC
      (`data-raw/pilot_tstats_identifiability.R`, metacomunidades de teste fora da referência,
      500 pseudo-observações): só as razões dão R² 0,87–0,89 para h e 0,56–0,58 para c;
      com `population_shifts()`, 0,99 e 0,95–0,96, recuperáveis na tolerância 0,05. Auditoria
      independente (Fable) antes da rodada final mudou o desenho do piloto e o refinamento de
      w. Limites: modelo do piloto é o mesmo que gera os dados, sem `population_sd`, com n = 10
      e `intraspecific_sd` = 2 fixos; `c` atenua com c alto e com `fraction`.
      Quarta rodada (substitutos do cati): auditoria completa do cati 0.99.6 achou bugs em
      `ComIndexMulti`, `ComIndex` (regional.pop, ordem de `sp`), `sum_Tstats`, rótulos de
      `Tstats`, p-valores e `ses()` (cati#13 a #21). Reescritos a partir das definições:
      `tstats_summary()`, `trait_flex()` (Lepš et al. 2011), `nested_variance()` (checa a
      ordem do aninhamento) e `community_index()` (quatro nulos, multivariado). Conferidos
      contra o cati onde ele está certo e na reanálise do capítulo 1 do Leandro.
      Auditoria Fable das funções novas: corrigido o denominador do nulo de T_IC.IR em
      `tstats()` (recalculado a partir dos valores sorteados, anticonservador; o cati faz o
      mesmo); `trait_flex()` com NA em `env`, variável chamada `y` e fórmula sem intercepto.
      Em aberto: o nulo de T_PC.PR (método publicado, denominador recalculado) tem tamanho
      um pouco acima do nominal na cauda inferior (0,068 contra 0,04); pensar num nulo que
      sorteie médias de população diretamente, com o denominador observado.
      Quinta rodada (PRs 47 e 49, ferramentas para dados de indivíduos): métodos `plot()` em
      ggplot2 para `tstats()`, `community_index()`, `trait_flex()` e `nested_variance()`
      (intervalos nulos aninhados ou SES; `null_intervals()` devolve a tabela);
      `trait_densities()` e `plot_population_traits()` (densidades por população e comunidade,
      ideia do TPD de Carmona et al. 2016, 2019; aviso quando a largura de banda única ajusta
      mal, com `highlight`); métricas clássicas de vizinhança (`mnnd`, `sdnnd`, `mst_length`,
      `trait_range` etc.); esforço amostral com `sample_individuals(cover, min_n)`,
      `subsample_individuals()` e `trait_rarefaction()`. Testadas com os dados reais do
      Leandro (983 anuros); `population_shifts()` se aplica a esses dados (espécies com ≥ 2
      populações de ≥ 2 indivíduos).
- [x] Funções que usam traits, como `assemble_community()`, com mais de um trait e com
      restrições na estrutura entre traits, como em `mvSIM()` e nos ajustes do mvMORPH:
      sem covariância (`"diagonal"`), taxas iguais (`"equal"`), variâncias ou correlações
      iguais (`"variance"`, `"correlation"`), matrizes proporcionais (`"proportional"`) ou
      compartilhadas (`"shared"`), e matriz definida pelo usuário. Definir como cada processo
      usa vários traits: distância multivariada na similaridade limitante, nicho
      multidimensional no filtro.
      Feito (estrutura entre traits): `trait_ou(sigma2 = )` aceita matriz de taxas ou lista
      nomeada com uma matriz (ou taxa) por regime, e `regimes` aceita um mapa simmap (de
      `trait_mk()`), com regimes, ótimos e taxas mudando dentro dos ramos; com `sigma2`
      escalar os valores são os mesmos de antes com a mesma semente. `rate_matrix()` monta as
      estruturas do `mvBM()`: `"default"`, `"diagonal"`, `"equaldiagonal"`, `"equal"` e, entre
      regimes, `"proportional"`, `"shared"` (mesmos autovetores), `"variance"`, `"correlation"`.
      Todas fazem sentido aqui porque o pacote já tem regimes (`paint_regimes()`, simmap). A
      matriz de índices inteiros do mvMORPH (restrições definidas pelo usuário) só serve para
      ajuste: na simulação o usuário passa a matriz. Validação em
      `data-raw/validation_mvtraits.R` (mvMORPH 1.2.3): covariâncias das pontas dentro de 2,9
      erros de Monte Carlo de `sum_k kronecker(R_k, C_k)` (mvSIM: 2,8), OU dentro de 3,1, e
      `mvBM()` recuperou as matrizes (mediana de 30 ajustes a menos de 9% de cada elemento).
      Ficou de fora: `alpha` matricial e `theta` por trait no OU (como `mvOU()`), e taxas por
      ramo de `trait_rates()` vezes uma matriz (estrutura proporcional por ramo), para não
      mexer em `R/traits_rates.R` enquanto `history_rates()` é ligada à metacomunidade.
      Feito (uso de vários traits, pedido em 2026-11-08): `assemble_community(distance = )`
      com `"euclidean"` (padrão, como antes), `"standardized"` e `"mahalanobis"` (covariância
      do pool ou `trait_cov`), na similaridade limitante e no filtro; a ajuda justifica a
      escolha (euclidiana conta duas vezes eixos correlacionados; Mahalanobis trata cada
      direção independente como um eixo; padronizada quando cada trait é um eixo distinto).
      Nicho com vários eixos ambientais em `growth_rates()` e `simulate_metacommunity(env = )`,
      com uma lista de traits por eixo e o produto das respostas, como em `simulate_static()`.
      Falta: nicho com correlação entre eixos (matriz de largura por espécie) na dinâmica;
      competição a partir da distância entre traits (hoje `competition_matrix()` é aleatória
      ou filogenética); paisagens que gerem vários eixos ambientais de uma vez.
      Auditoria (2026-11-08): corrigidos `theta` nomeado reciclado, simulação com vários eixos
      sem árvore (e `as_mc_data()`/`summary_stats()`/`sample_individuals()` a jusante), traits
      com NA na montagem, simmap em outra ordem de ramos; `theta` por trait; classes
      `rate_matrix` e `mc_assembly`; `plot_traits()`, `plot.rate_matrix()`, `plot_assembly()`;
      GAUSE 23x mais rápido com a mesma ordem; artigo "Correlated traits and assembly in trait
      space". Falta ainda: `alpha` matricial no OU (como `mvOU()`).
- [x] Modelo nulo dinâmico do DAMOCLES (Pigot & Etienne 2015): colonização e extinção
      local ao longo da árvore. Feito em `R/damocles.R`: `simulate_damocles()`,
      `damocles_loglik()`, `damocles_fit()` (ML em base R) e `damocles_test()` (MPD/MNTD contra
      DAMOCLES e contra sorteio aleatório); validado contra o pacote DAMOCLES em
      `data-raw/validation_damocles.R`. Falta: as variantes do pacote (colonização dependente
      do tempo, gamma_td; modelos com traits binários ou ternários, `model = 1, 2`;
      colonização dependente de traits ou de parentesco das simulações do artigo); amostragem
      incompleta do pool; ligar à saída de `simulate_metacommunity()` (vários sítios como
      comunidades locais da mesma árvore). Ajuste com taxas compartilhadas entre comunidades
      (`shared = TRUE`) feito em 2026-11-08; falta perfil de verossimilhança ou intervalo para
      as taxas, e taxas que variam entre comunidades com uma covariável. Regra de especiação
      relaxada (`sympatry`, probabilidade de as duas filhas ficarem presentes) feita em
      2026-11-08. Taxas por regime de ramo e com covariável por ramo (`regimes`,
      `edge_covariate`, `vary`), `clade_regimes()`, `damocles_lrt()` e `confint()` por perfil
      feitos em 2026-11-08 (PR A das ressalvas). PR B feito em 2026-11-08:
      `damocles_samples()` (lista de configurações com resumo), `damocles_partition_test()` e
      `random_regimes()` (partições aleatórias de mesma complexidade), `clade_regimes()` com
      nós, `dr_rates()` (DR de Jetz et al. 2012), conversão de BAMM e ClaDS em
      `data-raw/damocles_bamm.R` e `data-raw/damocles_clads.R`; `max_overlap` em
      `random_regimes()` (sem ele o teste contra partições aleatórias não tinha poder). Checado no S1
      (2026-11-14): levemente liberal (~0,08) e sem resolução com uma mudança; fica como
      diagnóstico. Verossimilhança integrada sobre configurações (`integrate = TRUE` em
      `damocles_samples()`) feita em 2026-11-22 (PR #161).
      Próximos, em ordem de
      facilidade: taxas por época (quadratura do fator integrante, sem EDO); trait discreto coevoluindo com a presença (estado
      presença × trait); traits contínuos e colonização dependente de parentesco só por
      simulação.

- [x] Análise de gradiente de traits de Ackerly & Cornwell (2007) (pedido em 2026-11-09):
      `trait_gradient()`, `trait_gradient_weights()`, `trait_gradient_test()`,
      `trait_gradient_phylo()` e `plot()`. Reimplementada das equações (o script do material
      suplementar não tem licença; só foi lido e usado para conferir: `leave_one_out = FALSE`
      bate com ele a 1e-14). Três correções: médias de sítio sem a espécie focal; pesos de
      sítio e de espécie separados; nulo e erro (troca de médias entre espécies como nulo
      padrão, curveball só para a correlação β–α, GLS por REML com erro de bootstrap em BM/OU).
      Validação: o curveball rejeita 26–66% nos testes de variância sem triagem de traits, por
      isso deixou de ser o padrão; o nulo por espécies fica em 4,7–7,3%, mas sobe a 10–17%
      quando trait e nicho têm sinal filogenético (associação herdada). Auditoria Fable feita
      e corrigida.
- [x] TGA, extensões (pedido em 2026-11-09): nulo `"phylo"` com as permutações filogenéticas
      de Lapointe & Garland (2001), conferidas com o PDF (k ≥ 1, valor de i vai para j), e nulo
      `"bm"`; validação: com trait e nicho filogenéticos o erro cai de 14–23% para 2–11%, e o
      `"bm"` falha para traits sem estrutura filogenética. `trait_gradient_brms()`: modelo
      bivariado em brms com β e média latentes, parte filogenética e não filogenética, λ com
      intervalo, priors explícitos, diagnósticos e `pp_check()`; OU com α dado (sugestão do
      usuário: A da covariância OU com raiz fixa). Com 18 espécies λ é bimodal e as cadeias não
      misturam. Validação com ~43 espécies (20 réplicas): λ = 1 recuperado em 8/10 (5 passam
      em todos os diagnósticos); λ = 0 recuperado em 8/10, mas nenhuma passa (ESS 180–400);
      4 réplicas com cadeias divididas. Auditoria Fable corrigida (nomes com espaço, Kish,
      diagnósticos de λ, loo por resposta, β NA para espécies sempre sozinhas).
      Validação 2 (4000 iterações, pesos de ocorrência, ~43 espécies): R-hat ≤ 1,03, mas
      divergências na maioria; λ = 0 de novo perto de 0 (10/10 com divergências); λ de Pagel
      0,5 NÃO é recuperado: medianas 0,007–0,81 (mediana 0,04), intervalo contém 0,5 em 12/20 e
      exclui 0 em 3/20; só 4/20 passam. Documentado em Limits.
- [x] TGA bayesiana reparametrizada em Stan próprio (pedido em 2026-11-09):
      `trait_gradient_bayes()` substitui `trait_gradient_brms()` (nunca na main); τ total e
      λ ~ beta(1, 1) por resposta, efeitos não centrados, cmdstanr (BSD) em Suggests, modelo
      em `inst/stan/` compilado no cache do usuário. Validação (60 réplicas, ~43 espécies):
      9–30 s por ajuste, 1 divergência em 60; λ = 0 → mediana 0,07; λ = 0,5 → 0,24, intervalo
      contém 0,5 em 17/20 (brms: 12/20, mediana 0,04); λ = 1 → 0,94. Falhas de diagnóstico
      só por ESS < 400.

- [x] Rodada de UX antes de fechar a 0.7.0 (pedido em 2026-11-08; concluída em 2026-11-09):
      equações da ajuda em LaTeX pelo KaTeX (PRs 46 e 48); vignette `branch-rates` (PR 42).
      PR 52: `plot_rates()` (taxas por ramo pintadas na árvore) e `plot()` do PCPS; mensagens de
      erro que nomeiam o argumento (`check_tree()`, `check_count()`); `@family` em 79 funções.
      PR 54: renomeações com aviso via `.Deprecated()` até a 1.0.0 (`traits_ou()` →
      `trait_ou()`, `fit_damocles()` → `damocles_fit()`, `nperm` → `n_perm`, `root_value` →
      `root`, `trait_mk(root)` → `root_state`, `$edge_rate` → `$edge_rates`, `colour` →
      `colours`; `tstats_summary(level)` passa a ser a cobertura). PR 55: todos os plots em
      ggplot2 (`Suggests`), retornando objetos ggplot com as tabelas em atributos.

**Concluído quando:** cada opção tiver teste e exemplo em vignette.

## Especiação acoplada à metacomunidade (número a definir, depois da v0.7.0)

Objetivo: fechar o limite da ponte Leibold–Januario. Hoje a árvore é dada e a especiação não
depende da metacomunidade. Plano completo, com o modelo, os modos de especiação, a validação e
as fases, em `dev/plano-especiacao.md`.

- [x] Fase 1: traits por população (espécie × sítio) com seleção local e fluxo gênico em
      `mc_dynamics()`, sem especiação (2026-11-12): `evolution_control()`, com deriva,
      fundadores, plasticidade e passos por geração; testes contra Lande (1976) e o equilíbrio
      migração–seleção. Neutralidade regional reproduzida qualitativamente em
      `data-raw/evolution_leibold.R`: só com extirpação, dispersão baixa e adaptação rápida
      (sorting de 0,99 para 0,04 com G = 50, contra 0,90 no controle sem resposta).
- [x] Fase 2a (feita em 2026-11-12): `simulate_evolving_metacommunity()`, `speciation_control()`
      (`"geographic"` com regras de clusters e gradual; `"ecological"`), árvore completa e
      reconstruída, extinção global, `as_metacommunity()`; validação 3 sem apoio (ρ ≈ 0).
      Revisada antes da 2b: brotamento, ligação por taxa de migração com persistência
      (`migration_min`, `reset_generations`), modo ecológico com persistência e fluxo reduzido
      (`min_generations`, `migration_max`) e competição pela sobreposição de nicho.
- [x] Fase 2b (feita em 2026-11-12): `"point"`, `"fission"` (partição espacial ou aleatória),
      `jump_var`, conclusão prolongada (fixa ou exponencial) com agrupamento das linhagens em
      espécies boas; validações 1 (Ewens) e 2 (γ e PBD).
- [x] Fase 2: divergência entre populações e especiação (iniciação por `"point"`,
      `"fission"`, `"geographic"` ou `"ecological"`, seguindo os quadros de Hubert et al.
      2015, e uma camada de conclusão prolongada como no PBD), com registro filogenético
      (árvore completa e reconstruída, tempos de iniciação e de conclusão) e extinção global;
      validação no limite neutro, contra o PBD e contra Desjardins-Proulx & Gravel (2012a).
- [x] Fase 3a (feita em 2026-11-12): séries por linhagem, `persistence()` (ε e τ de Januario et al.
      2025), `sample_individuals(source = "evolution")` para as estatísticas T e
      `landscape_matrix()` (kernel por matriz, para os dados do Marcos).
- [x] Fase 3b (feita em 2026-11-12): registro das mudanças de presença (`ranges`) e
      `range_history()`, simmap com estado = combinação de áreas ocupadas, na árvore completa
      ou reconstruída; `as_herodotools()`, `region_pool()` e `arrival_ages()` com áreas
      combinadas; `history_rates(overlap = TRUE)` na simpatria.
- [x] Bloco próprio, depois da Fase 3: G multivariada (vários traits com covariância
      genética, B ∝ W), pedida para simular os dados do Marcos (ECY25-0086; decidido em
      2026-11-12).
  - [x] Parte 1 (sem especiação): um trait por eixo de nicho, G e E como matrizes em
        `evolution_control()`, seleção G(Ω+P)⁻¹d, deriva MVN, resposta correlacionada nos
        eixos com `sigma = Inf`; `genetic_matrices()` (proporcional, independente, PCs
        compartilhados); `sample_individuals()` com um traço por coluna. Testes: G = 0,
        deriva Var(Δz) = G Σ 1/Nₑ, resposta em um passo, razão G21/G11.
  - [x] `maladaptation()` (desvio e lag load por população; Mahalanobis com vários traits)
        e artigo "Quantitative genetics in the metacommunity" com GIFs (carga de migração,
        resgate evolutivo, orientação da G, prioridade evolutiva; Leibold et al. 2019, Urban &
        De Meester 2009, Cabral e colaboradores).
  - [x] Parte 2: especiação com vários traits em `simulate_evolving_metacommunity()`
        (especiação ecológica pela distância de Mahalanobis sob P, salto MVN com `jump_var`
        matricial, sobreposição de nicho produto dos eixos); `env_time` com vários eixos;
        `drift_test()` (Ackermann & Cheverud 2004) e validação B ∝ W em
        `data-raw/validation_drift.R` (deriva contra seleção divergente no eixo menor da G).
- [x] Mapa de aninhamento e replicações (decidido em 2026-11-12; antes da Fase 4): tabela de
      quais configurações recuperam cada modelo publicado e quais mecanismos ficam de fora
      (genética individual de Urban & De Meester 2009, distúrbio de Leibold et al. 2019,
      restrições metabólicas, estágios e dinâmica geoclimática de Cabral e colaboradores/BioGEEM,
      tempo profundo do gen3sis). Replicar, nesta ordem: (i) a convergência de nicho regional de
      Leibold et al. 2019 (o artigo de genética quantitativa só mostra a monopolização); (ii) o
      efeito do atraso de colonização de Urban & De Meester 2009. Prioridade sobre o gen3sis,
      que é bom para tempo profundo e menos para tempo ecológico. O posicionamento (populações e
      genética quantitativa em tempo ecológico, módulos testáveis com a verdade conhecida;
      Cabral, Valente & Hartig 2017) vai para o README e para o preprint.
      Artigo "Nesting map" (2026-11-13): seis modelos, status, matriz mecanismo × modelo
      (`data-raw/figure_nesting_map.R`); posicionamento no README (mesmo PR).
      Feito (2026-11-13): rascunho do mapa em `dev/nesting-map.md` (seis modelos, fontes por
      item; BioGEEM só pelo preprint, Tabela S1 de Urban & De Meester 2009 não lida);
      `disturbance` no motor; replicação (i) em `data-raw/replication_leibold2019.R` e no
      artigo "Replicating Leibold et al. (2019)": neutralidade regional reproduzida com G ≥ 100;
      dominância local mais fraca e deriva regional mais rápida que no modelo deles (hipótese:
      imigrantes misturados à média). Testado (`immigrant_selection`, `data-raw/mechanism_leibold2019.R`):
      a seleção dos imigrantes não explica nenhuma das diferenças; deriva e amostragem de
      fundador das médias explicam a maior parte da deriva regional mais rápida; a dominância
      local fraca parece vir do G que não depende do tamanho da população (a testar com G
      dependente de N). Testado (`mutation_var`, variância por população com mutação e deriva):
      nenhuma espécie se perde, a neutralidade regional surge, mas a dominância local some
      (90-99% de manchas compartilhadas com Nm = 10); a dominância local com G constante vem da
      deriva das médias. A do modelo deles fica sem explicação (candidatos não testados:
      recrutamento em loteria, gerações sobrepostas, variância a partir de mutações novas).
- [x] Três mecanismos (pedido em 2026-11-13): (i) recrutamento em loteria nos microssítios que
      vagam (`recruitment = "lottery"`, `microsites`), (ii) gerações sobrepostas (`mortality`
      < 1) e (iii) variância construída por mutação e erodida pela seleção (`variance_selection`
      em `evolution_control()`, redução de Bulmer permanente). Testados em fatoriais
      (`data-raw/mechanisms_urban2009.R`, `data-raw/mechanisms_leibold2019_recruitment.R`,
      `data-raw/figures_mechanisms.R`) e seções nos dois artigos. Urban: a erosão pela seleção
      restaura o efeito de prioridade da variação permanente; gerações sobrepostas restauram a
      vantagem do melhor dispersor com mutação; loteria com gerações discretas não muda nada.
      Leibold: nenhum dos três produz dominância local; o resultado depende do regime de
      variância (G constante: perda de espécie; mutação a partir de G: manchas compartilhadas;
      a partir de zero ou erodida: species sorting). Em aberto: V_m maior que 0,5.
- [x] Replicação (iii), Hajian-Forooshani & Chase 2026 (PR #106, 2026-11-17): `env_pulse()` e o
      artigo `replication-disturbance`, estatisticamente indistinguível das simulações
      arquivadas pelos autores; o mapa de aninhamento passou a sete modelos.
- [x] Replicação (ii), Urban & De Meester 2009 (`pool_from`, `data-raw/replication_urban2009.R`,
      artigo `replication-urban`): a espécie que evolui por mutação vence o sítio novo em
      qualquer ordem de chegada e a evolução nas duas torna o sítio mais monopolizado, mas
      sem favorecer quem chega primeiro; variação permanente só reproduz com G constante (carga
      de variância no `mutation_var`); na grade de dispersão a evolução faz o pior dispersor
      vencer (região de maladaptação por fluxo gênico), sem a região de monopolização (sem
      evolução, o melhor dispersor vence). Correção no caminho: sítio fechado por `pool_from`
      não é mais sumidouro de emigrantes (eles ficam em casa); a primeira versão atribuía o
      resultado da dispersão ao custo da emigração, por engano. A perda
      da fonte por fluxo gênico ocorre com dispersão baixa, não alta. Os três mecanismos da
      lista para depois são também os candidatos aqui. Em aberto: o mapa como artigo.
- [ ] Fase 4: comparação com o gen3sis (GPL) e o MESS (sem licença declarada), só em
      `data-raw`, e medida de custo.
- [ ] Fase 5: experimentos (persistência contra especiação nas pontas com verdade conhecida;
      neutralidade regional contra taxas por ramo) e artigo.
- [x] Interface: função nova (decidido em 2026-11-08), com `as_metacommunity()` para os
      métodos atuais; nome provisório `simulate_diversification()`.
- [x] Nome final: fica `simulate_evolving_metacommunity()` (decidido em 2026-12-25). Modos e
      número de versão já saíram (0.8.0, quatro modos).
- [x] Avaliar as oito sugestões do ECY25-0086 para a Fase 1 (deriva explícita, G
      multivariada, plasticidade separada da genética, fundador mecanístico, ótimo variável no
      tempo, passos por geração, amostragem alocrônica e testes analíticos). Conferido em
      2026-11-17: sete feitas; a 5 (ótimo variável no tempo) está feita sem a saída de
      "tempo desde a mudança", que foi para o bloco A.

**Concluído quando:** as fases 1 a 4 tiverem testes, validação em `data-raw` e uma vignette.

## v0.8.0: traits, filogenia e biogeografia

Objetivo: transformar o desenho de Benício et al. (2021) em um fluxo do pacote e testar,
com a verdade conhecida, se ele separa tempo para especiação, taxas de diversificação
e conservação de nicho. Scripts e dados do artigo estão no Dryad
(https://doi.org/10.5061/dryad.sf7m0cg65).

Simular o cenário:

- [ ] Árvore e regiões geradas juntas, por exemplo com um simulador de GeoSSE, em cenários
      que variem especiação, extinção, dispersão e tempo de colonização por região.
- [ ] Filtragem por traits discretos, como os modos reprodutivos. `trait_mk()` (v0.4.0)
      já simula o trait com a história; falta o modelo de comunidade usá-lo.
- [ ] Duas regiões com pools próprios e dispersão limitada entre elas, usando a
      entrada da v0.4.0.
- [ ] Amostragem imperfeita: sítios, dias de coleta e espécies não detectadas.

Analisar, chamando os pacotes de referência sobre a estrutura comum:

- [ ] Riqueza por rarefação e extrapolação (`iNEXT`).
- [ ] Sinal filogenético em traits discretos: Rao decomposto nos nós (`adiv`, `ade4`).
- [ ] Diversificação por região: GeoHiSSE (Caetano et al. 2018), no lugar do GeoSSE
      usado no artigo, e testes baseados nas pontas, como FiSSE (Rabosky & Goldberg
      2017) e ES-sim (Harvey & Rabosky 2018).
- [ ] Curvas de linhagens no tempo por região (`ape`).
- [ ] DEC (BioGeoBEARS; Matzke 2014) e tempo de colonização por idades crown e stem.
- [ ] MPD, MNTD e análogos funcionais, com o pool definido em três extensões: só uma
      região, só a outra e as duas juntas (`picante`).
- [ ] Relação da diversidade com clima, clima passado e topografia nas três extensões.
- [ ] Diversificação em função de clima e topografia, com o RPANDA (Morlon et al. 2016).

Depois:

- [ ] Avaliar o fluxo: em que cenários ele recupera a causa simulada e com que frequência
      erra. Incluir árvore incompleta e poucos sítios, limitações citadas no artigo, e
      os falsos positivos de modelos SSE (Rabosky & Goldberg 2015). Comparar GeoSSE,
      GeoHiSSE e testes baseados nas pontas nos mesmos cenários.
- [ ] ClaSSE (Goldberg & Igić 2012) e outros modelos de Markov com k estados.
- [ ] SBEARS, do Herodotools. Conferir o que ele faz: entrou aqui como modelo contínuo,
      e o nome é Site Based Estimation of Ancestral Range of Species.

**Concluído quando:** um estudo de simulação mostrar quando o fluxo acerta e quando erra.
Esse estudo pode virar artigo próprio.

## v0.9.0: mais processos (concluída em 2026-11-17)

Objetivo: ampliar os cenários do simulador. Escolher pelo uso real.

- [x] Vários eixos ambientais: `env` com uma coluna por eixo e `env_time` em lista ou array.
- [x] Paisagens irregulares ou lidas de coordenadas: `landscape_points()`.
- [x] Distúrbio: `disturbance` (perda de populações) e `env_pulse()` (pulsos no ambiente, com
      duração e, desde a PR #107, frequência via `every`).
- [x] Recrutamento em loteria, gerações sobrepostas e abertura de sítios no tempo
      (`recruitment = "lottery"`, `microsites`, `mortality`, `pool_from`).
- [x] Kernel Gaussiano (`disp_shape`, PR #107) e dispersão variável no tempo (`dispersal_time`,
      `kernels`, `kernel_step`, PR #108), com o artigo "Dispersal and disturbance through time"
      (PR #110, exemplo de pulso de inundação).

Para depois da 0.9.0 (proposto em 2026-11-17):

- [ ] Null models restritos com bordas para preditores contínuos e para o simulador. Em
      `pcps_test()`, o toro numa grade com bordas rejeitou 6% a 25% sem relação real.
      `patch_permutations()` cobre só eventos; candidato: Constant Moran permutation
      (Arthur 2024), a testar.
- [ ] Gerador de ambiente temporal fiel ao de Thompson et al. (2020), como alternativa
      a `env_over_time()`.

**Concluído quando:** os itens escolhidos tiverem testes e exemplo em vignette. Fechada
em 2026-11-17 com os itens marcados, que têm testes e artigos.

## v1.0.0: CRAN e artigo

Objetivo: API estável e pacote no CRAN.

- [x] Nomes antigos removidos em 2026-12-25, antes da 1.0.0 e do CRAN, porque ninguém usava o
      pacote: `traits_ou()`, `fit_damocles()` e os argumentos renomeados (lista no `NEWS.md`).
- [x] Congelar a API (2zzzh, 2026-12-28): `tests/testthat/test-api.R` compara as assinaturas
      com `api.txt`.
- [x] Busca de bugs antes de submeter (`dev/estrategia-bugs.md`): frentes 1 a 8 fechadas em
      2026-12-28 (2zzzi e 2zzzl, PRs #361 e #368).
- [x] Tirar `Remotes` do `DESCRIPTION` (2zzu, PR #300): `treeshapesim` e `cmdstanr` ficam
      em `Suggests` com `Additional_repositories`.
- [x] `cran-comments.md` e `R CMD check --as-cran` local, com e sem os dois `Suggests` fora do
      CRAN.
- [x] `rhub` e `win-builder` (2026-12-28, PRs #370 e #371): só a nota de submissão nova no
      win-builder (R release e devel); atlas, mkl, nold, donttest e ubuntu-clang sem notas no
      R-hub. A `nosuggests` não chegou a checar o pacote (imagem sem `libRlapack.so`); no lugar
      dela, check local só com as dependências obrigatórias, limpo.
- [x] Conferir o tempo dos exemplos e das vignettes (check mais curto no PR #336; exemplos
      lentos encurtados no PR #340).
- [ ] Submeter ao CRAN e criar a tag `v1.0.0`.
- [ ] Depois de aceito no CRAN: acrescentar ao README o badge de downloads do CRAN (cranlogs). Até lá,
      só o do Zenodo tem contagem; o do CRAN mostraria "null".
- [ ] Artigo de software. Periódico e momento a definir; depende do manuscrito do
      pcps-sim (ver abaixo).

**Concluído quando:** o pacote estiver aceito no CRAN.

**Levantamento de 2026-12-20 (pedido do usuário): o que falta para a 1.0.0 e o CRAN.**
Situação: versão 0.18.0.9000, 151 funções exportadas, nenhuma issue aberta, R CMD check limpo
nas cinco plataformas do CI (passo de check de cerca de 15 minutos no GitHub Actions, com
testes e vignettes). Pré-requisitos da linha "v1.0.0 (CRAN)" acima: bloco A fechado (0.10.0);
blocos I, K e L fechados; ainda abertos o bloco J (artigo-vitrine, combinado antes da 1.0.0) e
a Fase 4 do bloco B (só `data-raw`, não muda a API, pode ir depois). O que falta, por ordem:
(a) as cinco funções experimentais: `dormancy_control()` (E3 e E4 cumpridos em 2026-12-20; E6 em espera até a minor seguinte à
0.19.0),
`trophic_control()`, `trophic_levels()`/`trophic_stats()`, `adaptive_dynamics()` e
`dispersal_lineages()`, ainda sem avaliação. Decisão: na 1.0.0, ou cada uma sai do rótulo, ou
continua exportada como experimental, com o rótulo e o aviso de que a API pode mudar (o CRAN
aceita); a segunda opção não bloqueia o CRAN. **Decidido em 2026-12-25:** o rótulo sai de todas
na 1.0.0, sem esperar o E6; `trophic_control()` teve E1, E2, E4 e E5 avaliados e cumpridos em
2026-12-25 (registrado no artigo; falta só o E6). A versão do CRAN será a 1.0.0. (b) Decidir o nome final de
`simulate_evolving_metacommunity()` (recomendado manter) e congelar a API: as renomeações com
`.Deprecated()` saíram em 2026-12-25. (c) DESCRIPTION: tirar `Remotes`;
`treeshapesim` e `cmdstanr` não estão no CRAN e ficam em `Suggests` com
`Additional_repositories` (r-universe), usados só com `requireNamespace()`; conferir que testes,
exemplos e vignettes passam sem eles (`_R_CHECK_FORCE_SUGGESTS_=false`). (d) Tempo: o CRAN pede
check de cerca de 10 minutos; medir testes, exemplos e as três vignettes do pacote, e mover o que
for lento para `skip_on_cran()` ou para os artigos (hoje só um `skip_on_cran()`). (e)
`cran-comments.md`, `R CMD check --as-cran` local, `rhub` e `win-builder`. (f) Bloco J. (g)
Submissão e tag `v1.0.0`. Estimativa: (b) a (e) e (g) são cerca de uma semana de trabalho; (a)
depende de quantas funções saem do rótulo (cada uma é uma rodada de critérios, como a da
`dormancy_control()`); (f) é um artigo longo.
Em 2026-12-20, (c), (d) e (e) feitos, salvo `rhub` e `win-builder` (2zzu).
Em 2026-12-25, o nome de (b) ficou decidido: `simulate_evolving_metacommunity()` não muda.
Em 2026-12-25, (a) ficou resolvido (o rótulo saiu de todas, PR #340) e a versão passou a
1.0.0. Restam `rhub`, `win-builder`, (f) e (g).
Em 2026-12-28, `rhub` e `win-builder` feitos (PRs #370 e #371). Restam (f), que não bloqueia o
CRAN, e (g).

## Depois da 1.0.0

- [ ] **`env_cue` com `evolution`.** Adiado em 2026-12-29, por decisão do usuário. Hoje a
      germinação por sinal ambiental segue o ótimo e a largura de nicho da espécie em `traits`,
      e não a média genética, a plasticidade nem a variância de cada população. Por isso a
      germinação não evolui, e deixa de acompanhar o crescimento onde a população se afasta do
      ótimo da espécie. A ajuda de `dormancy_control()` já avisa. Decidido pelo usuário
      em 2026-12-29: seguir o estado genético da população entra como opção, e o comportamento
      atual continua como padrão, de modo que os resultados anteriores não mudam.
      Fixar os critérios antes de rodar e conferir: sem a opção, resultados `identical()` aos
      de hoje; vários traits, loci e seleção de habitat com banco; e as
      validações de dormência com evolução e do efeito de armazenamento.
- [ ] **Passo dos motores mais leve, em R puro.** Pedido pelo usuário em 2026-12-30, depois da
      avaliação do motor em C++ de 2zzzt. Parte do tempo de cada passo não é conta, é custo do
      próprio R, maior em matrizes pequenas. Dois ajustes medidos em 2026-12-30 sem mexer em `R/`
      (`data-raw/step_overhead.R`), com resultados idênticos nos quatro casos:
      (i) os blocos `eval(quote({...}), st)` são interpretados a cada passo, porque o R compila
      funções e não código citado; compilar cada bloco uma vez, ou passá-los a funções;
      (ii) `sweep()` transpõe a matriz duas vezes (`aperm()`); trocar por
      `x * rep(v, each = nrow(x))` nas chamadas por coluna.
      Juntos, em ms por passo: 0,079 para 0,057 (25 sítios × 6 espécies, sem evolução), 0,29 para
      0,17 (o mesmo com evolução), 0,77 para 0,60 a 0,71 (100 × 20) e 5,8 para 4,8 (400 × 50): de
      1,1 a 1,7 vezes. Critérios: resultados `identical()` com a mesma semente em todas as opções
      dos três motores, testes sem mudança e o tempo por passo medido antes e depois.
- [ ] **Núcleo opcional em C++, só se o item acima não bastar.** O motor de 2zzzt em C++ é 4 a 9
      vezes mais rápido que o mesmo motor em R, mas é bem mais simples que o do pacote (sem
      estocasticidade demográfica nem as outras opções), e o ganho não se transfere direto. Custo:
      compilador, `src/` e validar de novo. Recomendação: não levar para o pacote antes da 1.0.0.

## Pendências e decisões

- **Ordenação PCPS na vignette `whole-tree`.** Pedido em 2026-11-08: além de PCPS 1 contra o
  ambiente, mostrar a ordenação das comunidades no plano PCPS 1 × PCPS 2 com o ambiente como
  tamanho (ou cor) dos círculos, em R base ou em ggplot2 (só na vignette, via `Suggests`).
  Ver se `pcps_test()` guarda os escores do segundo eixo e as posições das espécies (biplot).
- **Imigração na grade.** Decidido em 2026-11-07: argumento `immigration` em
  `simulate_metacommunity()` e `mc_dynamics()`, com `"poisson"` como padrão (código original,
  sementes antigas iguais) e `"multinomial"` conservando os dispersores, como o mcomsimr. No
  cenário da diferença (grade, dispersão 0,001, extirpação 0,02, alfa contando sítios vazios):
  1,51 com Poisson, 1,61 com multinomial e 1,61 no mcomsimr. O multinomial custa o mesmo em
  dispersão baixa e até 20 vezes mais em dispersão alta (10 x 10 sítios, 50 espécies).
- **Erros no artigo de Thompson et al. (2020).** Tabela 1 (beta), faixa de dispersão,
  conversão do ambiente em postos e metade dos imigrantes no cenário de
  competição-colonização não batem com o código. Vale citar isso no artigo do pacote.
- **Dependências do hub.** Decidido em 2026-11-07: `Imports` só com `ape` e pacotes base
  (`graphics`, `grDevices`, `parallel`, `stats`, `utils`); todo o resto em `Suggests`, chamado
  com `requireNamespace()`. O `purrr`, que só dava a barra de progresso, foi para `Suggests`.
- **Código em MATLAB.** Os suplementos não trazem licença. Decidido em 2026-11-21 (fase 2 do
  rOpenSci): pedir aos autores (Peres-Neto e Leibold) permissão para distribuir as traduções
  sob MIT e perguntar se querem constar em `Authors@R` (`ctb` ou `cph`), e corrigir já a
  redação (`DESCRIPTION` dizia que tudo vinha das equações publicadas). E-mail enviado em
  2026-11-21; aguardando resposta. Se recusarem ou não
  responderem, reescrever `node_test()`, `node_contrasts()`, `phylo_vector()` e
  `trait_partition()` a partir dos artigos e apêndices, com o Octave só para conferir.
  **Feito em 2026-12-25:** as quatro funções foram reescritas sem consultar o corpo das
  traduções: uma leitura separada produziu a especificação (entradas, saídas, fórmulas, ordem dos
  sorteios) e o código novo saiu dela, da ajuda e dos Apêndices A e B de 2012. O código antigo só
  serviu para comparar resultados: 261 comparações, 259 iguais (tolerância 1e-10) e 2 em que um
  valor de p muda em um sorteio por empate. Depois de pronto, o código foi
  conferido com o texto e as equações de Leibold et al. (2010) e do suplemento: a codificação, a
  Figura S2, a estatística e o R2 são iguais (teste em `test-node.R`). O código MATLAB do
  suplemento não foi usado. A semiparcial do pacote usa os pesos dos sítios e a do artigo não: nos
  dafnídeos a diferença vai até 0,05. O arquivo do suplemento de 2012
  aparece no figshare como CC0 (10.6084/m9.figshare.3554034.v1), mas a página do suplemento diz
  "Copyright Authors"; para o de 2010 não se achou licença.
  `food_web_dynamics()` foi escrito a partir das equações; o MATLAB de McPeek só foi rodado.
- **Protocolo estático.** O texto de Peres-Neto et al. (2012) dá `h` entre 0,5 e 1 e usa
  **L** como abundância, sem Poisson nos trechos lidos (a etapa 1 não veio). O pcps-sim
  usa `h` entre 0 e 30 e Poisson, e o manuscrito atribui isso a Peres-Neto et al.
  (2012): conferir essa citação, talvez a fonte seja Dray & Legendre (2008).
- **Appendix C.** Não dá a distribuição de `a` nem a escala de `b`; diz que a presença
  vem de um valor "normally generated", o que gera muito ruído (a legenda da Fig. 4
  comenta o ruído). `simulate_logistic()` usa uniforme por padrão e aceita
  `draw = "normal"`. O cenário III é ambíguo. O código de Ives & Helmus (2011,
  `PGLMM_model_simulations.m`, em `~/Downloads/3567789/`) esclarece parte disso: `a` é
  N(0; 0,5), `b` tem desvio 1 na amostra de espécies, a presença vem de `rand` (uniforme),
  e a redução U(0,5; 1) entra uma vez por gradiente, enquanto o Appendix C a aplica uma
  vez. `simulate_logistic()` adotou esses valores na 0.5.1, e a redução fica uma só, como
  no Appendix C. O resultado da Tabela 5 está no artigo de validação.
- **Validar `simulate_logistic()` com PGLMM.** Feito em 2026-11-07, em
  `data-raw/validation_pglmm.R` (phyr 1.1.3, só no script; árvore balanceada de 32 espécies,
  40 sítios, 100 réplicas por cenário, 900 ajustes sem falha). Modelo
  `y ~ x + (1 | sp) + (x | sp__)`, binomial. Sem a redução por sítio, o PGLMM recupera a
  simulação: fração filogenética da variância das inclinações 0,00, 0,48 e 1,00 para lambda
  0, 0,5 e 1, igual à obtida das inclinações verdadeiras; teste da inclinação filogenética com
  5-6% de rejeição em lambda 0, 71% em 0,5 e 100% em 1; variâncias 10-15% abaixo, viés
  conhecido do ajuste binário. Com a redução padrão U(0,5; 1), que o modelo não tem, as
  variâncias caem à metade, mas a fração e as rejeições não mudam; um intercepto aleatório de
  sítio não corrige. `slope_sd` é o desvio amostral das inclinações (padronizadas por
  `scale()`), não o do processo: com lambda 1 nesta árvore, a variância do processo é 1,48.
  Isso ficou explícito na ajuda.
- **treeshapesim.** O artigo de integração com o comdynamite usa `species_traits()`,
  `competition_matrix()`, `landscape_implicit()` e `simulate_metacommunity()`: mudar
  assinatura ou saída delas quebra o site do treeshapesim. Quando `extinct_tips()` (antes
  `prune_tips()`, renomeada no PR #8 de lá) estiver na `main` de lá, pôr o link do artigo no README ou em `evaluating-methods`. O
  comdynamite fica só em `Config/Needs/website` no treeshapesim, sem dependência circular.
- **Sessão anterior.** A sessão que começou o pacote não foi avisada por aqui de que o
  desenvolvimento mudou de lugar. Commits novos dela vão divergir do `main`.
- **pcps-sim.** Se a submissão for duplo-cega, avaliar se o `NEWS.md` pode manter "Code
  from the pcps-sim project". A vignette `evaluating-methods` compara permutações
  livres e do toro, tema próximo do piloto de validade sob H0 daquele projeto.
- **Resultados pré-calculados.** Os `.rds` em `vignettes/` vêm de
  `data-raw/vignette_ecology.R` e `data-raw/vignette_method.R`. Se o modelo mudar,
  é preciso rodar os scripts de novo e revisar os números citados no texto.
- **Páginas órfãs do site.** Resolvido em 2026-11-07: o deploy passou a `clean: true` (com
  `clean-exclude: .nojekyll`), que apaga do `gh-pages` o que o site não gera mais. Na
  comparação com um site construído localmente, sobravam só 5 figuras antigas de artigos.
- **`data-raw/hex_dynamite.R`.** Removido em 2026-11-07; o logo atual (opção F1) vem de
  `data-raw/hex_sticker.R`.

## Referências citadas neste roadmap

- Desdevises, Y., Legendre, P., Azouzi, L., & Morand, S. (2003). *Evolution*, 57, 2647–2652. https://doi.org/10.1111/j.0014-3820.2003.tb01508.x
- Desjardins-Proulx, P., & Gravel, D. (2012a). *The American Naturalist*, 179, 137–144. https://doi.org/10.1086/663196
- Desjardins-Proulx, P., & Gravel, D. (2012b). *Ecology and Evolution*, 2, 1781–1790. https://doi.org/10.1002/ece3.292
- Drury, J., Clavel, J., Manceau, M., & Morlon, H. (2016). *Systematic Biology*, 65, 700–710. https://doi.org/10.1093/sysbio/syw020
- Leibold, M. A., & Chase, J. M. (2018). *Metacommunity Ecology*. Monographs in Population Biology 59. Princeton University Press. https://doi.org/10.2307/j.ctt1wf4d24

Conferidas no Crossref em 2026-11-05.

- Benício, R. A., et al. (2021). *Journal of Biogeography*, 48, 2211–2225. https://doi.org/10.1111/jbi.14145
- ter Braak, C. J. F. (2019). *Methods in Ecology and Evolution*, 10, 1962–1971. https://doi.org/10.1111/2041-210X.13278
- Caetano, D. S., et al. (2018). *Evolution*, 72, 2308–2324. https://doi.org/10.1111/evo.13602
- Csilléry, K., et al. (2012). *Methods in Ecology and Evolution*, 3, 475–479. https://doi.org/10.1111/j.2041-210x.2011.00179.x
- Dray, S., & Legendre, P. (2008). *Ecology*, 89, 3400–3412. https://doi.org/10.1890/08-0349.1
- Clavel, J., et al. (2015). *Methods in Ecology and Evolution*, 6, 1311–1319. https://doi.org/10.1111/2041-210x.12420
- Duarte, L. D. S., et al. (2016). *Methods in Ecology and Evolution*, 7, 937–946. https://doi.org/10.1111/2041-210x.12547
- Duarte, L. D. S., et al. (2023). *Ecography*, 2023. https://doi.org/10.1111/ecog.06544
- Goldberg, E. E., et al. (2011). *Systematic Biology*, 60, 451–465. https://doi.org/10.1093/sysbio/syr046
- Goldberg, E. E., & Igić, B. (2012). *Evolution*, 66, 3701–3709. https://doi.org/10.1111/j.1558-5646.2012.01730.x
- Guzman, L. M., et al. (2022). *Ecology*, 103. https://doi.org/10.1002/ecy.3683
- Hubert, N., Calcagno, V., Etienne, R. S., & Mouquet, N. (2015). *Ecology Letters*, 18, 864–881. https://doi.org/10.1111/ele.12458
- Harvey, M. G., & Rabosky, D. L. (2017). *Methods in Ecology and Evolution*, 9, 984–993. https://doi.org/10.1111/2041-210x.12949
- Ives, A. R., & Helmus, M. R. (2011). *Ecological Monographs*, 81, 511–525. https://doi.org/10.1890/10-1264.1
- Legendre, P. (2008). *Journal of Plant Ecology*, 1, 3–8. https://doi.org/10.1093/jpe/rtm001
- Januario, M., Pinsky, M. L., & Rabosky, D. L. (2025). *Ecology Letters*, 28, e70021. https://doi.org/10.1111/ele.70021
- Leibold, M. A., Govaert, L., Loeuille, N., De Meester, L., & Urban, M. C. (2022). *Annual Review of Ecology, Evolution, and Systematics*, 53, 299–326. https://doi.org/10.1146/annurev-ecolsys-102220-024934
- Leibold, M. A., Urban, M. C., De Meester, L., Klausmeier, C. A., & Vanoverbeke, J. (2019). *Proceedings of the National Academy of Sciences*, 116, 2612–2617. https://doi.org/10.1073/pnas.1808615116
- Leibold, M. A., et al. (2010). *Ecology Letters*, 13, 1290–1299. https://doi.org/10.1111/j.1461-0248.2010.01523.x
- Matzke, N. J. (2014). *Systematic Biology*, 63, 951–970. https://doi.org/10.1093/sysbio/syu056
- McPeek, M. A. (2017). *Evolutionary Community Ecology*. Monographs in Population Biology. Princeton University Press. https://doi.org/10.23943/princeton/9780691088778.001.0001
- Morlon, H., et al. (2016). *Methods in Ecology and Evolution*, 7, 589–597. https://doi.org/10.1111/2041-210x.12526
- O'Meara, B. C., Ané, C., Sanderson, M. J., & Wainwright, P. C. (2006). *Evolution*, 60, 922–933. https://doi.org/10.1111/j.0014-3820.2006.tb01171.x
- Nakamura, G., et al. (2023). *Journal of Biogeography*, 51, 533–543. https://doi.org/10.1111/jbi.14610
- Pontarp, M., et al. (2019). *Methods in Ecology and Evolution*, 10, 450–460. https://doi.org/10.1111/2041-210x.13129
- Prangle, D., et al. (2014). *Statistical Applications in Genetics and Molecular Biology*, 13, 67–82. https://doi.org/10.1515/sagmb-2013-0012
- Pudlo, P., et al. (2015). *Bioinformatics*, 32, 859–866. https://doi.org/10.1093/bioinformatics/btv684
- Raynal, L., et al. (2019). *Bioinformatics*, 35, 1720–1728. https://doi.org/10.1093/bioinformatics/bty867 (verificada no Crossref em 2026-11-11)
- Roberts, D. R., et al. (2017). *Ecography*, 40, 913–929. https://doi.org/10.1111/ecog.02881 (verificada no Crossref em 2026-11-11)
- Rabosky, D. L., & Goldberg, E. E. (2015). *Systematic Biology*, 64, 340–355. https://doi.org/10.1093/sysbio/syu131
- Rabosky, D. L., & Goldberg, E. E. (2017). *Evolution*, 71, 1432–1442. https://doi.org/10.1111/evo.13227
- McArdle, B. H., & Anderson, M. J. (2001). *Ecology*, 82, 290–297. https://doi.org/10.1890/0012-9658(2001)082[0290:FMMTCD]2.0.CO;2
- Peres-Neto, P. R., & Kembel, S. W. (2015). *Plant Ecology*, 216, 709–724. https://doi.org/10.1007/s11258-014-0405-0
- Peres-Neto, P. R., et al. (2012). *Ecology*, 93, S14–S30. https://doi.org/10.1890/11-0494.1
- Pigot, A. L., & Etienne, R. S. (2015). *Ecology Letters*, 18, 153–163. https://doi.org/10.1111/ele.12395
- Robert, C. P., et al. (2011). *PNAS*, 108, 15112–15117. https://doi.org/10.1073/pnas.1102900108
- Ruffley, M., et al. (2019). *Ecology and Evolution*, 9, 13218–13230. https://doi.org/10.1002/ece3.5773
- van der Plas, F., et al. (2015). *Ecology*, 96, 1502–1515. https://doi.org/10.1890/14-0454.1
- Urban, M. C., Strauss, S. Y., Pelletier, F., Palkovacs, E. P., Leibold, M. A., Hendry, A. P., De Meester, L., Carlson, S. M., Angert, A. L., & Giery, S. T. (2020). *Proceedings of the National Academy of Sciences*, 117, 17482–17490. https://doi.org/10.1073/pnas.1918960117
- Violle, C., Enquist, B. J., McGill, B. J., Jiang, L., Albert, C. H., Hulshof, C., Jung, V., & Messier, J. (2012). *Trends in Ecology & Evolution*, 27, 244–252. https://doi.org/10.1016/j.tree.2011.11.014
- Vehtari, A., et al. (2017). *Statistics and Computing*, 27, 1413–1432. https://doi.org/10.1007/s11222-016-9696-4
- Wood, S. N. (2010). *Nature*, 466, 1102–1104. https://doi.org/10.1038/nature09319

Conferidas no Crossref em 2026-11-10 (item do `pcps.curve()`).

- Debastiani, V. J., & Duarte, L. D. S. (2014). *Frontiers of Biogeography*, 6, 144–148. https://doi.org/10.21425/F5FBG22943
- Diniz-Filho, J. A. F., Rangel, T. F., Santos, T., & Bini, L. M. (2012). *Evolution*, 66, 1079–1090. https://doi.org/10.1111/j.1558-5646.2011.01499.x
- Duarte, L. D. S., Debastiani, V. J., Carlucci, M. B., & Diniz-Filho, J. A. F. (2018). *Ecology*, 99, 385–398. https://doi.org/10.1002/ecy.2081
- Peres-Neto, P. R., Dray, S., & ter Braak, C. J. F. (2017). *Ecography*, 40, 806–816. https://doi.org/10.1111/ecog.02302
- Zelený, D. (2018). *Journal of Vegetation Science*, 29, 953–966. https://doi.org/10.1111/jvs.12688

Conferida no Crossref em 2026-12-03 (item 2zs).

- Barton, N. H., Etheridge, A. M., & Véber, A. (2017). *Theoretical Population Biology*, 118, 50–73. https://doi.org/10.1016/j.tpb.2017.06.001

Conferidas no Crossref em 2026-12-29 (estatísticas de modelos auxiliares, bloco C, xiv).

- Barbier, M., Bunin, G., & Leibold, M. A. (2025). *Peer Community Journal*, 5, e1. https://doi.org/10.24072/pcjournal.483
- Fasiolo, M., & Wood, S. N. (2018). ABC in ecological modelling. Em S. A. Sisson, Y. Fan & M. Beaumont (eds.), *Handbook of Approximate Bayesian Computation* (cap. 20, pp. 597–622). Chapman & Hall/CRC. https://doi.org/10.1201/9781315117195-20
- König, C., Wüest, R. O., Graham, C. H., Karger, D. N., Sattler, T., Zimmermann, N. E., & Zurell, D. (2021). *Journal of Biogeography*, 48, 1541–1551. https://doi.org/10.1111/jbi.14106
- Nott, D. J., Ong, V. M.-H., Fan, Y., & Sisson, S. A. (2018). High-dimensional ABC. Em S. A. Sisson, Y. Fan & M. Beaumont (eds.), *Handbook of Approximate Bayesian Computation* (cap. 8, pp. 211–241). Chapman & Hall/CRC. https://doi.org/10.1201/9781315117195-8
- Ovaskainen, O., Rybicki, J., & Abrego, N. (2019). *Ecography*, 42, 1877–1886. https://doi.org/10.1111/ecog.04444
- Prangle, D. (2018). Summary statistics. Em S. A. Sisson, Y. Fan & M. Beaumont (eds.), *Handbook of Approximate Bayesian Computation* (cap. 5, pp. 125–152). Chapman & Hall/CRC. https://doi.org/10.1201/9781315117195-5
- Sisson, S. A., Fan, Y., & Beaumont, M. (eds.) (2018). *Handbook of Approximate Bayesian Computation*. Chapman & Hall/CRC. https://doi.org/10.1201/9781315117195
- Zurell, D., Pollock, L. J., & Thuiller, W. (2018). *Ecography*, 41, 1812–1819. https://doi.org/10.1111/ecog.03315
