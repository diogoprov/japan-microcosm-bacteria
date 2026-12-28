# Fase 1 — Plano de análise: estrutura interna com sjSDM + db-RDA

Status: **rascunho para aprovação. Nada foi rodado.**
Base: dados curados na Fase 0 (`data/derived/`, relatório `output/02_qc_report.html`).

---

## 1. Perguntas e predições

O experimento manipulou recurso (seed/no seed), predador (via inoculação e
distúrbio) e dispersão (vizinhança rook). As perguntas da Fase 1:

| # | Pergunta | Predição |
|---|---|---|
| Q1 | O predador estrutura a comunidade bacteriana através das presas (cascata)? | O efeito de *Didinium* sobre as bactérias diminui quando *Paramecium*/*Colpidium* entram no modelo. Patches com *Colpidium* (bacterívoro) se distinguem mais. |
| Q2 | O recurso (seed vs. alga) filtra bactérias? | Há efeito de seed, maior nos OTUs heterotróficos. Os PERMANOVAs descritivos da Fase 0 já sugerem R² ≈ 0,02–0,06. |
| Q3 | Existe sinal espacial (mass effects via palito)? | Há fração espacial positiva em escala fina, porque a dispersão transfere bactérias entre vizinhos. |
| Q4 | A estrutura interna difere entre patches? | Patches recém-defaunados (idade baixa, só em High) e de borda devem ter partição dominada por espaço ou codistribuição, e menos por ambiente. Patches com *Didinium* devem ter mais "ambiente". |
| Q5 | Que OTUs respondem a quê? | OTUs prevalentes (incluindo o grupo *Legionella*-like) devem ser dominados por codistribuição/ambiente; OTUs raros, por espaço. |

**Limite de inferência (Fase 0):** o distúrbio tem n = 2 paisagens por nível e
a idade do patch só varia em High. Tudo o que se compara entre tratamentos de
distúrbio é **descritivo**. A inferência é sobre patches dentro das paisagens.

## 2. Unidades e dados

- **Amostras:** 290 com ≥ 2000 reads procarióticos (N2 = 74, N3 = 66, H2 = 81,
  H3 = 69).
- **Exclusões em sensibilidade:** os 2 patches marcados `pilot_2014`
  (H3-10-1, H3-2-3).
- **Respostas — dois conjuntos.** Um modelo só de presença/ausência perderia a
  maior parte da comunidade: os 48 OTUs com prevalência > 90% carregam 71% dos
  reads.
  - **R-PA (presença/ausência):** OTUs com prevalência entre 10% e 90%
    (n = 466; 29% dos reads). É o componente de turnover, o "species
    sorting" clássico.
  - **R-AB (abundância):** os 150 OTUs mais abundantes (94% dos reads),
    usando contagens rarefeitas a 2000 reads.

## 3. Preditores

### Ambiente (`env`, efeitos lineares, padronizados)

| Variável | Tipo | Nota |
|---|---|---|
| `seed` | binária | recurso |
| `didinium_jae` | binária | população estabelecida (Fase 0) |
| `log1p(paramecium)`, `log1p(colpidium)` | contínuas | presas, contagem semana 6 |
| `land_id` | fator (4 níveis) | intercepto por paisagem; absorve distúrbio e réplica |

- **Fora do modelo principal:**
  - `chla_w6`: é consequência da herbivoria de *Paramecium*, um mediador, e
    entra só em sensibilidade.
  - `patch_age`: entra num modelo só das paisagens High (seção 5, M4).
- **Colinearidade:** checar VIF e correlações antes de ajustar. *Didinium* e
  *Paramecium* são negativamente correlacionados por construção, e é por isso
  que a cascata é testada pela comparação entre modelos (M1a vs. M1b).

### Espaço (`spatial`)

- MEMs construídos **por paisagem** sobre o lattice completo 10×10 (rook,
  binário, `torus = FALSE`). Os patches não sequenciados também trocavam
  dispersores, então a rede tem de ser a real.
- Depois os MEMs são subconjuntados para os patches amostrados. Mantenho só os
  MEMs com I de Moran positivo.
- Os MEMs entram como **matriz bloco-diagonal**: os MEMs de cada paisagem valem
  zero nas outras. O espaço então descreve só a estrutura dentro de cada
  paisagem, sem confundir com a diferença entre paisagens.
- Total esperado: cerca de 4 × 40 colunas. Isso é controlado por
  regularização elastic net no `linear(..., lambda, alpha)` do sjSDM. Não faço
  seleção forward dentro do JSDM.
- **Comparabilidade com o JAE:** uma versão com `torus = TRUE` entra só como
  sensibilidade.
- **Covariável de borda:** número de vizinhos no lattice (2, 3 ou 4). Patches
  de borda recebem menos dispersão, o que é relevante para Q3 e Q4.

### Bióticos (`biotic`)

- Matriz de covariância residual entre OTUs, `bioticStruct()` com
  regularização.
- Interpreto como **codistribuição**, não como interação: JSDMs não separam
  interação de ambiente não medido (Poggiato et al. 2021, *TREE*,
  doi:10.1016/j.tree.2021.01.002).

## 4. Estratégia de ajuste (sjSDM 1.0.7, CPU)

**Modelo principal: um modelo conjunto com as 4 paisagens (n = 290).** O
alternativo, um modelo por paisagem (n = 66–81), estima mal a covariância
residual com centenas de OTUs. Os modelos por paisagem entram só como checagem
descritiva da Q4 entre tratamentos.

- **Família:**
  - R-PA: `binomial("probit")`, o padrão do pacote e o usado no framework de
    estrutura interna.
  - R-AB: `"nbinom"` sobre as contagens rarefeitas. A documentação do pacote
    chama essa família de "still somewhat experimental".
  - Plano B para R-AB, se não convergir ou ficar instável:
    `gaussian("identity")` sobre CLR. Decido pela estabilidade entre seeds e
    pelo ajuste.
- **Regularização:**
  - `lambda` e `alpha` de `env`, `spatial` e `biotic` são escolhidos por
    `sjSDM.tune` com validação cruzada em k = 5 folds.
  - Os folds são **blocos espaciais**: quadrantes 5×5 dentro de cada paisagem,
    para não vazar autocorrelação.
  - Grade pequena: cerca de 30 combinações.
- **Configuração:** `iter` ≈ 150–300 (definido pela curva de loss),
  `sampling = 1000`, `se = TRUE` para os coeficientes ambientais.

### Diagnósticos

O modelo não é bayesiano, então não há R-hat nem ESS. Os equivalentes:

1. **Convergência:** histórico de loss estabilizado (figura obrigatória).
2. **Estabilidade:** refit com 5 seeds; partições globais e por sítio devem
   variar pouco (reporto o desvio-padrão entre seeds).
3. **Desempenho preditivo fora da amostra:** AUC por OTU (R-PA) e correlação
   observado-predito (R-AB) na CV espacial. Comparo com um modelo nulo só com
   `land_id`.
4. **Checagem de calibração:** prevalência e riqueza simuladas vs. observadas
   por sítio, o análogo de uma checagem preditiva posterior.

## 5. Modelos

| Modelo | Respostas | env | Objetivo |
|---|---|---|---|
| **M1a** "efeito total" | R-PA, R-AB | seed + *Didinium* + `land_id` | efeito do predador sem as presas |
| **M1b** "cascata" | R-PA, R-AB | M1a + log presas | quanto do efeito de *Didinium* passa pelas presas (Q1) |
| **M2** estrutura interna | R-PA, R-AB | M1b + borda | `anova()` → `internalStructure()` para sítios e OTUs (Q3–Q5) |
| **M3** protistas como respostas | R-PA + *P*, *C*, *D* (presença) | seed + `land_id` | covariâncias residuais protista–bactéria como sinal complementar da cascata |
| **M4** só High | R-PA | M1b + `patch_age` | efeito da idade/defaunação (Q4), n = 150 |

### Leitura da cascata (Q1)

1. Comparo os coeficientes de *Didinium* por OTU entre M1a e M1b. A atenuação
   mediana e a fração de OTUs cujo efeito perde suporte indicam quanto do
   efeito passa pelas presas.
2. Comparo a fração ambiental do `anova()` entre M1a e M1b.
3. É uma leitura de **mediação descritiva**, não um teste causal formal.

### Estrutura interna (Q4–Q5)

- `anova(M2)` dá as frações global, por sítio e por espécie de env, space e
  codist. Uso R² de McFadden, tratando as frações compartilhadas com
  `"discard"` e com `"proportional"` (reporto as duas).
- Relaciono as partições por sítio com: seed, *Didinium*, idade do patch
  (High), borda, riqueza, **LCBD** (Hellinger, por paisagem) e a unicidade
  ambiental e espacial (`plotAssemblyEffects`). É aqui que a sua ideia de LCBD
  entra no fluxo.
- **Modelagem das partições por sítio:** regressão beta em `brms`, com priors
  explícitos, efeito de grupo por paisagem e CAR na grade. Faço diagnósticos
  completos (R-hat, ESS, divergências, checagens preditivas posteriores).
- Relaciono as partições por OTU com: prevalência, abundância média, filo e o
  grupo *Legionella*-like.

## 6. Complemento: db-RDA e partição de variação (ponte com o JAE)

- **Respostas:** Hellinger sobre as contagens rarefeitas e Aitchison (rCLR). A
  Fase 0 mostrou que as duas famílias discordam (r ≈ 0,64), então reporto
  ambas.
- **Por paisagem**, com os mesmos blocos do JAE: ambiente (seed), *Didinium*,
  presas, MEMs broad e fine. `varpart()` com R² ajustado.
- **Seleção de MEMs:** forward selection com double-stopping criterion
  [CITAR: Blanchet et al. 2008 — não verifiquei]. Faço isso por paisagem e
  separadamente para as bactérias.
- **Pooled:** db-RDA com `land_id` como condicionante e permutações restritas
  dentro da paisagem (`how(blocks = land_id)`).
- **Ressalva:** a fração ambiental pode ser inflada quando ambiente e espécies
  são ambos espacialmente autocorrelacionados (Clappe et al. 2018, *Ecology*,
  doi:10.1002/ecy.2376). *Didinium* é espacialmente agregado no JAE, então
  aplico o ajuste deles (fração ambiental corrigida por MSR) se o pacote
  estiver disponível. Senão, faço permutações espacialmente restritas.
- **Resultado comparável ao JAE:** um painel mostrando como a partição das
  bactérias se compara à partição dos protistas publicada (descritivo).

## 7. Sensibilidade (rodadas reduzidas, só os resultados principais)

1. Limiar de profundidade: 1000 e 5000 reads.
2. Excluir os 2 patches `pilot_2014`.
3. *Didinium* = contagem bruta da semana 6 em vez do flag JAE.
4. Linha do lattice (`x`) como fator de lote proxy em `env`.
5. MEMs com `torus = TRUE`.
6. Janela de prevalência de 20–80% para R-PA.
7. `chla_w6` em `env`.

## 8. Confundimento espacial

As falhas de sequenciamento são agrupadas por linha (Fase 0), *Didinium* é
espacialmente agregado e a regularização encolhe mais os MEMs do que poucos
preditores ambientais. Por isso:

- Comparo os coeficientes ambientais com e sem `spatial` (Hui et al. 2024,
  *MEE*, doi:10.1111/2041-210x.14420, discutem o problema).
- Reporto quanto a fração ambiental muda.
- Interpreto a fração espacial só quando ela sobrevive à sensibilidade 4.

## 9. Execução, tempo e produtos

| Passo | Script | Tempo estimado (M5 Pro, CPU) |
|---|---|---|
| Preparar matrizes, MEMs, folds | `analysis/04_prepare_phase1.R` | < 1 min |
| Tuning por CV (R-PA, R-AB) | `analysis/07_sjsdm_tune.R` | ~30–90 min (**confirmo antes**) |
| Ajustes M1–M4 + 5 seeds + anova | `analysis/08_sjsdm_fit.R` | ~30–60 min |
| db-RDA / varpart | `analysis/06_dbrda.R` | ~10 min |
| Modelos `brms` das partições por sítio | `analysis/09_site_partitions_brms.R` | ~15 min |
| Relatório | `analysis/10_phase1_report.qmd` | — |

Os modelos ajustados vão em `output/models/*.rds` e as figuras em
`output/figures/`. Os tempos são estimativas e vou medi-los no primeiro
ajuste-piloto (com poucas iterações) antes do tuning completo.

## 10. Decisões que preciso de você

1. **Modelo principal conjunto** (4 paisagens, MEMs bloco-diagonais) vs. **um
   por paisagem**. Recomendo o conjunto.
2. **Abundância:** `nbinom` (experimental) com gaussiano/CLR como plano B, ou
   ir direto no gaussiano/CLR.
3. Incluir **M3** (protistas como respostas)? É barato e diz algo sobre a
   cascata, mas soma mais uma camada de interpretação.
4. Rodar o **tuning por CV** (~1 h) ou começar com regularização fixa
   (`lambda = 0.01`, `alpha = 0.5`, como na documentação) e tunar só se o
   desempenho preditivo for ruim.

## Referências verificadas

- **Leibold et al. (2022)**, *Oikos*, "The internal structure of
  metacommunities". Citado na documentação do `sjSDM::internalStructure`. O
  preprint (bioRxiv, doi:10.1101/2020.07.04.187955) foi verificado; o DOI da
  versão final não.
- **Pichler & Hartig**, *Methods Ecol. Evol.*, doi:10.1111/2041-210x.13687
  (sjSDM).
- **Poggiato et al. (2021)**, *TREE*, doi:10.1016/j.tree.2021.01.002.
- **Hui et al. (2024)**, *Methods Ecol. Evol.*, doi:10.1111/2041-210x.14420.
- **Clappe et al. (2018)**, *Ecology*, doi:10.1002/ecy.2376.
- **Livingston et al. (2017)**, *J. Anim. Ecol.* 86: 501–510,
  doi:10.1111/1365-2656.12639.
- **Blanchet et al. 2008:** não verificado, deixado como `[CITAR]`.

---

## 11. Resultado do piloto (2026-10-15)

Modelo M2 com regularização fixa (`lambda = 0.01`, `alpha = 0.5` em todos os
componentes), 176 MEMs (44 por paisagem), `sampling = 1000`, CPU.

| Passo | Tempo |
|---|---|
| Ajuste R-PA (466 OTUs, probit), 200 iterações | 166 s (0,8 s/iteração) |
| Ajuste R-AB (150 OTUs, nbinom), 200 iterações | 150 s (0,8 s/iteração) |
| `anova()` com 500 samples, R-PA | **4005 s (67 min)** |

- **Convergência:** a loss estabiliza em cerca de 50 iterações (R-PA) e
  150 iterações (R-AB; −0,18% entre 150 e 200). O `nbinom` convergiu, então o
  plano B gaussiano/CLR não foi necessário até aqui.
- **Partição inválida:** o `anova()` produziu frações impossíveis. O R² de
  McFadden espacial foi 1,08 e o completo 0,12; a fração compartilhada tripla
  foi −2,18; o Nagelkerke chegou a ≈ −10¹⁹⁸. O submodelo só espacial teve
  deviance menor que o modelo completo, o que indica reestimativas instáveis.
  A causa provável são os 176 MEMs com regularização fraca.
- **Custo:** o `anova()` domina o tempo. Com 5000 samples ele seria inviável
  na escala planejada (5 seeds × 5 modelos).

**Ajustes antes da Fase 1 completa (a decidir):**

1. Reduzir o bloco espacial: os primeiros ~10–20 MEMs por paisagem (escalas
   ampla a intermediária) e/ou `lambda` espacial maior escolhido por CV.
2. Repetir o `anova()` num modelo reduzido para checar se as frações ficam no
   intervalo [0, 1] antes de escalar.
3. Rodar o `anova()` só no modelo final de cada conjunto de resposta, com
   estabilidade entre seeds avaliada nos coeficientes e na loss, não em
   repetições do `anova()`.

## 12. Teste com espaço reduzido e decisão (2026-10-15)

Script `analysis/07_sjsdm_spatial_test.R`: R-PA com 15 MEMs por paisagem
(60 colunas), `lambda` espacial = 0,1 e 300 iterações; `anova()` com 500
samples (73 min).

Critérios: log-verossimilhanças ordenadas Null ≤ submodelos ≤ Saturated, o
modelo completo ajustando melhor que cada submodelo aninhado, e frações de
McFadden entre 0 e 1. **Resultado: FALHOU.**

| Modelo | log-verossimilhança | R² McFadden |
|---|---|---|
| Null | −78 940 | 0 |
| Só ambiente (A) | −76 113 | 0,036 |
| Só associações (B) | −58 254 | 0,262 |
| Só espaço (S) | −79 874 | −0,012 |
| Completo | −60 395 | 0,235 |
| Saturated | −63 466 | — |
| Compartilhada A+B+S | — | −0,302 |

- O "saturado" ajustou pior que o completo.
- O submodelo só de associações ajustou melhor que o completo.
- O espaço ficou abaixo do modelo nulo.

Esses problemas aparecem também com o bloco espacial reduzido. A partição por
reajuste de submodelos do `anova()` não é confiável para estes dados, então o
problema não é só o número de MEMs.

**Decisão:** migrar a estrutura interna para **Hmsc**. O espaço entra como
efeito latente por sítio, com as paisagens separadas no espaço de coordenadas,
e a partição de variância vem do preditor linear (`computeVariancePartitioning`).
O sjSDM fica só como referência; o tempo do piloto do Hmsc está em
`analysis/08_hmsc_pilot.R`.

## 13. Piloto Hmsc (2026-10-15)

`analysis/08_hmsc_pilot.R`: R-PA (466 OTUs × 290 sítios), probit, efeitos
fixos do M2 e efeito latente espacial por amostra (paisagens separadas em
100 unidades de coordenada). Rodada curta: 2 cadeias × 100 iterações.

- **Tempo:** 34 s no total, 0,34 s/iteração. A projeção para 5000 iterações
  por cadeia (cadeias em paralelo) é de ~0,5 h. O número de fatores latentes
  ainda estava em 5 no fim do piloto; se ele crescer numa rodada longa, o
  tempo aumenta. Espero 0,5–2 h por modelo.
- **Partição de variância:** `computeVariancePartitioning` rodou em 1,4 s, e
  as frações somam 1 em todos os OTUs. Os valores do piloto (cadeias não
  convergidas, só para checar o funcionamento): paisagem 0,49; seed 0,07;
  presas 0,06; *Didinium* 0,01; borda 0,02; espaço latente 0,35. **Não
  interpretar.**

## 14. Hmsc M2 (R-PA) — diagnósticos da rodada de produção (2026-10-15)

`analysis/09_hmsc_fit.R`: 4 cadeias, transient 2500, 250 amostras, thin 10.
Levou 56,5 min. Diagnósticos em `analysis/10_hmsc_diagnostics.R`.

| Parâmetros | n | R-hat mediano | R-hat máx. | % R-hat > 1,1 | ESS mín. |
|---|---|---|---|---|---|
| Beta (efeitos fixos) | 4194 | 1,02 | 1,51 | 4,8% | 76 |
| Omega (1000 pares sorteados) | 1000 | 1,02 | 2,03 | 11,9% | 46 |
| **Alpha (escala espacial dos fatores)** | 6 | **4,6–5,9** | — | — | **12–22** |

### Beta por covariável

- **Bem convergidos:** *Didinium*, borda e *Colpidium* (R-hat máx. ≤ 1,13).
- **Pior convergência:** seed (10,5% > 1,1), a dummy High_3 (17,6%), o
  intercepto e *Paramecium*.

### Outros resultados

- **Fatores latentes:** 6 nas 4 cadeias.
- **Ajuste explicativo** (dentro da amostra; inflado pelos fatores latentes):
  AUC mediano 0,90 (0,81–0,98); R² de Tjur mediano 0,41 (0,22–0,66).

**Conclusão: NÃO convergiu.** O componente espacial (Alpha) está longe de
convergir, e esse é justamente o componente que entra na partição
"espaço". A partição de variância e as associações não devem ser
interpretadas.

### Opções de correção

1. Aumentar `thin` para 100: o tempo vai a ~9–10 h, rodando de madrugada com
   `nohup`.
2. Limitar o número de fatores latentes (`nfMax = 3`) para melhorar a mistura.
3. Combinar 1 e 2.

## 15. Rodadas noturnas thin = 100 (2026-10-15/16)

Duas rodadas com 4 cadeias, transient 2500, 250 amostras e thin 100 (27 500
iterações por cadeia). Diagnósticos em
`output/phase1/hmsc/*_t100_*_convergence.csv`.

| Modelo | Tempo | Beta R-hat máx. (% > 1,1) | Omega R-hat máx. (% > 1,1) | ESS mín. Beta / Omega | Fatores | AUC / Tjur R² (medianas, dentro da amostra) |
|---|---|---|---|---|---|---|
| nf livre | ~7,5 h | 1,73 (7,3%) | 2,58 (15,7%) | 274 / 146 | 6 | 0,90 / 0,41 |
| **nfMax = 3** | 82 min | **1,04 (0%)** | **1,09 (0%)** | **383 / 187** | 3 | 0,87 / 0,37 |

### Alpha (escala espacial)

As duas rodadas têm a mesma configuração nas 4 cadeias: um fator espacial
com α ≈ 3,1 unidades de coordenada e os demais não espaciais (α = 0).

- **R-hat = Inf e ESS = 0** vêm de duas coisas: troca de rótulo (o fator
  espacial ocupa posições diferentes em cada cadeia) e um amostrador que
  quase não sai do valor da grade discreta.
- **A configuração é reprodutível, mas a incerteza da escala espacial não é
  estimada.** A partição é condicional a α ≈ 3,1.

### Modelo nf livre

Os Betas que não convergem (seed, High_3) diferem *entre* cadeias, mesmo com
ESS alto dentro de cada cadeia. Os fatores não espaciais extras competem com
os efeitos fixos: a fração de seed cai de 0,050 (nfMax = 3) para 0,010.

### Estabilidade da partição por cadeia (nfMax = 3)

As frações variam ±0,002 entre cadeias: paisagem 0,138–0,141; seed
0,050–0,051; presas 0,026; *Didinium* 0,007–0,008; borda 0,006; aleatório
0,769–0,773. No modelo nf livre, a variação vai até ±0,03.

### Decisão proposta

Adotar **nfMax = 3** como modelo principal de R-PA. Antes de interpretar:

1. **Separar o componente aleatório.** "Random: sample" junta o fator
   espacial e os não espaciais, isto é, espaço e codistribuição. A
   estrutura interna exige separar os dois por fator.
2. **Ajuste por validação cruzada** em blocos espaciais.
3. **Sensibilidade a α:** fixar a escala em valores alternativos.

## 16. Partição com o aleatório separado por fator (2026-10-16)

`analysis/11_hmsc_vp_split.R` reproduz `computeVariancePartitioning` no modelo
nfMax = 3. Ele separa o componente "Random: sample" em fator espacial
(α > 0) e fatores não espaciais (α = 0, a codistribuição). O total aleatório
confere com o do Hmsc (0,771). Os grupos fixos diferem em ≤ 0,003, porque o
Hmsc tira a média do total fixo e da divisão separadamente.

| Componente (média sobre 466 OTUs) | Fração |
|---|---|
| Paisagem | 0,142 |
| Seed | 0,049 |
| Presas | 0,025 |
| *Didinium* | 0,007 |
| Borda | 0,006 |
| **Espacial (1 fator, α ≈ 3,1)** | **0,326** |
| **Não espacial (2 fatores)** | **0,445** |

Também calculei um análogo exploratório por sítio: a fração dos desvios
quadráticos do preditor linear de cada componente. Médias: fixo 0,24;
espacial 0,40; não espacial 0,36. **Ainda não interpretar:** falta a
validação cruzada e a sensibilidade a α.

## 17. Plano: validação cruzada espacial e sensibilidade a α

### 17.1 Validação cruzada em blocos espaciais (`analysis/12_hmsc_cv.R`)

- **Blocos:** quadrantes 5 × 5 de cada paisagem, 16 blocos no total.
  - **4 folds.** Cada fold deixa de fora **um quadrante de cada paisagem**, e
    os folds giram os quadrantes entre as paisagens. Assim cada fold de
    treino contém as 4 paisagens, o que é necessário porque `land_id` é
    efeito fixo.
  - Os quadrantes têm 5 patches de lado, maiores que a escala espacial
    estimada (α ≈ 3,1). Só os patches da borda do bloco têm vizinhos no
    treino.
- **Previsão para os sítios deixados de fora:** efeitos fixos mais o fator
  espacial interpolado a partir das coordenadas (condicional gaussiano do
  Hmsc). Os fatores não espaciais valem 0 em sítios novos.
- **Fora desta rodada:** a previsão condicional às outras espécies
  (`partition.sp`) multiplica o custo pelo número de grupos de espécies.
- **MCMC:** as mesmas configurações do modelo principal (4 cadeias,
  transient 2500, 250 amostras, thin 100, nfMax = 3), via
  `computePredictedValues(m, partition = fold, nParallel = 4)`. Os folds
  rodam em sequência.
- **Métricas:** AUC e R² de Tjur por OTU, com `evaluateModelFit`. Comparo
  com o ajuste dentro da amostra (AUC 0,87; Tjur 0,37) e reporto a queda.
- **Linha de base (opcional, mesmo custo):** a mesma CV para um modelo só com
  efeitos fixos, sem nível aleatório. Mostra quanto o fator espacial melhora
  a previsão de sítios não amostrados.
- **Custo estimado:** 4 folds × ~60–80 min, cerca de **4–5 h**, ou ~8–10 h
  com a linha de base.

### 17.2 Sensibilidade a α (`analysis/13_hmsc_alpha_sens.R`)

O amostrador não sai do valor da grade para α, então a escala espacial ficou
fixada na prática em 3,1. Refaço o modelo nfMax = 3 com a grade de α
restrita a {0, α*} (probabilidade 0,5 cada), de modo que cada fator seja não
espacial ou tenha a escala α*:

| Rodada | α* | Pergunta |
|---|---|---|
| S0 | só 0 (sem espaço) | quanto da fração espacial passa para a codistribuição? |
| S1 | 1,5 (metade) | a partição muda com uma escala mais curta? |
| S2 | 6,2 (dobro) | e com uma escala mais longa? |

- **Saídas:** a partição separada (script 11), a correlação dos Betas com o
  modelo principal e o WAIC (`computeWAIC`) para comparar os ajustes.
- **Custo:** 3 rodadas × ~82 min. Podem rodar em paralelo com a CV, já que a
  máquina tem 18 núcleos e cada rodada usa 4. Total de ~1,5–2 h, ou ~2,5 h
  com tudo em paralelo.

### Rodada noturna proposta

CV (4–5 h, sem linha de base) e as 3 rodadas de α em paralelo, tudo com
`nohup` e diagnósticos automáticos. Resultado na manhã seguinte.

## 18. Resposta da Kayoko e documentos de 2013 (2026-10-16)

K. Fukumori respondeu às perguntas 1–5 e subiu a pasta "Protist data in
Japan" no Dropbox. Copiei para `data/raw/` o desenho original
(`design_landscapes_japan.xlsx`) e o protocolo de 2013
(`protocol_nies_2013.docx`).

- **Q1, códigos de inoculação:** confirmados (1 = *Paramecium*,
  2 = *Colpidium*, 3 = vazio). A planilha de desenho tem a mesma legenda.
- **Q2, `Inoc_D_N`:** a Kayoko não lembra o significado.
  - Na planilha de desenho, a coluna de *Didinium* da semana 2 bate
    exatamente com `Inoc_D` (32 patches na paisagem 2), e `Inoc_D_N` não
    existe lá.
  - O protocolo diz que todos os tratamentos tiveram condições iniciais
    idênticas.
  - **Correção:** a curadoria agora usa `Inoc_D` para N2 e H2. Antes usava
    `Inoc_D_N` para N2, o que estava errado. Afeta só
    `didinium_inoculated`, que nenhum modelo da Fase 1 usa.
- **Q3, flag de *Didinium*:** a regra de população estabelecida foi
  confirmada. Ela não lembra se os 8 patches foram corrigidos à mão.
- **Q4 e Q5, sequenciamento e dados brutos:** ela não tem os registros e
  passou a pergunta ao George.
- **Q8, torus:** respondida pelo protocolo. A dispersão corria ao longo de
  cada linha e coluna, de uma borda à outra, sem dar a volta, o que confirma
  `torus = FALSE`.
- **Nova pergunta para o George — como os patches perturbados foram
  substituídos.**
  - O JAE diz "meio esterilizado".
  - O protocolo de 2013 (um plano anterior ao experimento) diz "patches sem
    protistas, inoculados com alga e bactérias no início" (mesma idade).
  - Se o protocolo foi seguido, o distúrbio zerou os protistas mas não a
    comunidade bacteriana, e `patch_age` mede a idade dos protistas. Isso
    muda a interpretação da idade do patch (M4/Fase 4) para as bactérias.

## 19. Arquivos do piloto de 2014 (Sequences_george.zip, 2026-10-16)

K. Fukumori reencaminhou o e-mail do George de maio de 2014. Extraí os
anexos para `data/raw/pilot2014/` (somente leitura, fora do git).

**Conteúdo:**

- `centers.fasta`: 206 OTUs representativos.
- `derep.fasta`: 69 104 leituras únicas.
- `sorted.fasta` e `readmap.uc`: mapeamento das leituras aos OTUs.
- `taxonomy_silva/`: atribuições CREST/SILVA, tabela de OTUs e figuras.

As 20 amostras são do piloto, não da rodada completa. A numeração dos OTUs
(`OTU_0`…) não corresponde à da tabela completa (`OTU_000001`…).

**O que isso diz sobre o pipeline** (inferência a partir dos arquivos; não
documentado):

- Os arquivos `derep`/`sorted`/`centers` e o `readmap.uc` (formato usearch)
  sugerem agrupamento estilo **UPARSE**. O "r1.5" no nome da tabela completa
  é compatível com um raio de OTU de 1,5% (OTUs a ~97%).
- O nome das leituras (`run7_pool1_sample2_read9`) indica sequenciamento
  multiplexado em pools.
- A taxonomia é **CREST** sobre SILVA: a coluna `lca` da tabela completa é
  a saída do classificador LCA do CREST.
- As leituras pareadas têm todas **400 pb** e o primer já foi removido.
  - Elas começam logo depois do sítio de 341F, cerca de 140 pb antes do
    sítio de 515F. Isso é compatível com a região **V3–V4** (par 341F/805R),
    mas o par de primers não está confirmado.

**Dominante do piloto:** `OTU_0` tem 39% das leituras e o CREST o classifica
como *Unknown Legionellaceae genus*. Isso é consistente com os OTUs
*Legionella*-like que dominam a rodada completa (~30%). Agora temos a
sequência desse OTU (400 pb), o que permite:

1. BLAST e posicionamento filogenético do grupo dominante (envia a sequência
   ao NCBI; pedir autorização antes).
2. Usá-la como referência se a rodada completa for recuperada.

O piloto também tem 7 OTUs eucarióticos (plastídios etc.).

## 20. E-mails de 2013 com a Silke (encaminhados pela Kayoko, 2026-10-16)

Conversa de abril a agosto de 2013 entre George e **Silke Langenheder**
(Department of Ecology and Genetics/Limnology, Uppsala University;
[e-mail removido] em 2013, endereço a confirmar).

- **Preparo das amostras:**
  - A Silke recomendou não pré-filtrar, porque perderia bactérias
    filamentosas e mesmo assim deixaria flagelados passarem.
  - Para culturas densas, recomendou centrifugar alíquotas e congelar o
    pellet, citando o método de um artigo dela de 2005 na L&O (não
    verificado; o PDF não veio junto).
  - Ela usava 10 000 g. O George só tinha uma centrífuga de ~4000 g, e ela
    disse que não bastaria. O protocolo de extração de 2014 usou 10 000 g.
  - O George pretendia incluir o biofilme raspado das placas.
  - As amostras viajaram congeladas, sem etanol.
- **Ausente:** primers, plataforma e pipeline.
- **Observação do George (01/08/2013), útil para a interpretação:**
  - A abundância alta de *Paramecium* em H2 faria sentido pelos cistos de
    *Didinium*. Na semana 5, H2 tinha só 5 patches com muitos cistos,
    contra 14 em H3.
  - A hipótese dele: patches com cistos controlariam a colonização dos
    vizinhos recém-perturbados.
  - Hipótese dele, não testada. É relevante para ler o fator espacial do
    Hmsc.

## 21. Mais e-mails encaminhados pela Kayoko (2014–2017, recebidos em 2026-10-16)

- **"microbes in microcosms..." (jun/2014), orçamento e autoria:**
  - O laboratório da S. Langenheder orçou as 400 amostras em ~80 000–100 000
    SEK, incluindo extração de DNA, PCR, sequenciamento e técnico. Eles
    ainda iam testar extração em placas de 96 poços.
  - **Um bioinformata do grupo dela analisaria os dados sem custo, mas
    exigia coautoria.** Logo, a rodada completa provavelmente foi processada
    por ele: S. Langenheder e o bioinformata devem entrar na lista de
    autores, e é ele quem teria os FASTA da rodada completa.
  - Restavam 380 amostras: todos os patches de duas paisagens No e duas High.
  - O George escreveu que preferia passar a liderança do projeto adiante.
- **"bacteria samples" (jul/2014), extração:**
  - As extrações foram feitas em Austin por uma estudante do laboratório
    Leibold, **Helen Wang**, com o protocolo que já temos
    (`protocol_for_bacteria_samples_GFL.docx`). A centrifugação foi no
    laboratório Marcotte.
  - Para a pergunta sobre ordem de processamento e lotes, as pessoas certas
    são o Mathew ou a Helen.
- **"data + lab ideas" (nov/2016), entrega dos dados:**
  - Os dados chegaram da Silke via Mathew em 07/11/2016.
  - Os anexos são os mesmos 4 arquivos que já temos (otusums, otutable,
    taxonomia SILVA e RDP). **Não há FASTA** da rodada completa.
- **"dropbox folder" (ago/2017):** nada novo em relação ao e-mail que já
  tínhamos.

**Próximo passo sugerido:** pedir à S. Langenheder (ou ao bioinformata) as
sequências representativas dos OTUs da rodada completa
(`all_samples...otus_r1.5`) e os detalhes do pipeline.

## 22. Sensibilidade a α — resultados (2026-10-16)

Rodadas S0, S1 e S2 (`analysis/13`), cada uma com 4 cadeias, thin 100 e
nfMax = 3, ~85–88 min.

| Rodada | α* | Beta R-hat máx. (% > 1,1) | Omega R-hat máx. (% > 1,1) | WAIC | Fixo | Espacial | Não espacial |
|---|---|---|---|---|---|---|---|
| Principal | grade padrão (α ≈ 3,1 obtido) | 1,04 (0%) | 1,09 (0%) | — | 0,229 | 0,326 | 0,445 |
| S0 | só 0 | 1,04 (0%) | 1,10 (0%) | 188,69 | 0,248 | 0 | 0,752 |
| S1 | {0; 1,5} → os 3 fatores ficaram em 1,5 | 1,03 (0%) | 1,09 (0%) | 188,55 | 0,204 | 0,678 | 0,118 |
| S2 | {0; 6,2} | 1,33 (11%) | 2,77 (54%) | 188,60 | 0,219 | 0,223 | 0,557 |

**Diagnóstico (ainda sem interpretação ecológica):**

- S0 e S1 convergiram. S2 não convergiu.
- **O WAIC é praticamente igual em todas as rodadas** (diferença ≤ 0,14),
  então os dados não distinguem a escala espacial.
- **A fração fixa total é robusta** (0,20–0,25), e o total aleatório
  também (0,75–0,80).
- **A divisão do aleatório entre "espacial" e "não espacial" não é
  identificável** neste modelo. Ela depende do prior de α: 0 → 0,68 de
  espaço. Com um único nível aleatório, o espaço e a codistribuição trocam
  variância livremente.

**Consequência:** a estrutura interna (espaço vs. codistribuição) não pode
ser lida deste modelo.

**Próximo modelo proposto:** dois níveis aleatórios nas mesmas unidades:

- um **espacial** (`sData`, com 1–2 fatores);
- um **não espacial** (unidade de amostra, com 2–3 fatores).

É a forma usual no Hmsc de separar a autocorrelação espacial da associação
residual, e assim cada parte tem seu próprio nível. Faço a mesma checagem de
sensibilidade a α antes de interpretar.

A CV espacial ainda está no fold 1 de 4 depois de 6 h, por concorrência de
CPU com as rodadas de α (agora terminadas).

## 23. Pasta "PredProt" no Google Drive (Catalina, encontrada em 2026-10-16)

Pasta de Catalina (conta Humboldt), criada em 2025-08-06. Conteúdo:

- `DATA Diogo and Silke-20250806T182315Z-1-004.zip` (2,1 GB, ago/2025).
  - O nome segue o padrão de download dividido do Google Drive, então deve
    ser a **parte 4** de uma pasta chamada "DATA Diogo and Silke".
  - As partes 1–3 não aparecem para a conta pessoal do DBP.
  - Pode conter leituras brutas ou sequências da Silke; o conteúdo não foi
    verificado.
- `RoadMap.docx` (Catalina, dez/2025): bactérias vs. consumidores, efeito do
  predador, recurso, espaço, cadeia trófica e distúrbio; métodos planejados
  GLM, varpart e JSDM.
- `JSDM Demo Videos` (Jasper, jan/2026): dois tutoriais de Hmsc. O grupo dela
  também planeja usar Hmsc.
- Uma cópia da tabela de OTUs (do Jasper) e uma subpasta "Content from old
  dropbox folder" criada pela conta institucional do DBP, que não está
  conectada aqui.

Pendente:

- Perguntar à Catalina sobre as partes 1–3. Já está incluído no rascunho
  para ela.
- Abrir a parte 4 para listar o conteúdo, o que exige baixar 2,1 GB.

## 24. Leituras brutas da rodada completa (parte 4 do zip da PredProt, 2026-10-16)

O zip `DATA Diogo and Silke-…-1-004.zip`, enviado pela Catalina, contém a
pasta `US_files from Uppmax/151009_M00485_0230_000000000-AHWAP`: a entrega
da rodada **MiSeq** feita pelo cluster Uppmax, com FASTQ por amostra e
gráficos de qualidade. Os FASTQ foram copiados para
`data/raw/miseq_2015_AHWAP/part4/` (2,0 GB, somente leitura, fora do git).

**O que as leituras estabelecem:**

- **Plataforma:** Illumina MiSeq, 2 × 300 pb (corrida 230, flowcell AHWAP,
  09/10/2015).
- **Primers, lidos diretamente nas sequências:**
  - R1 começa com `CCTACGGGTGGCTGCAG`, o sítio 341F (`CCTACGGGNGGCWGCAG`),
    depois de um espaçador de 0–3 bases.
  - R2 começa com `GACTACAAGGGTATCTAATCC`, o sítio 805R
    (`GACTACHVGGGTATCTAATCC`).
  - Logo, região **V3–V4** com o par **341F/805R** (referência dos primers
    `[CITAR: Herlemann et al. 2011 — não verifiquei]`).
- **Cobertura da parte 4:** 79 amostras, todas presentes na tabela de OTUs
  (H2 22, H3 19, N2 21, N3 17). Destas, 22 têm só R1 ou só R2: o download
  dividido cortou os arquivos, e o restante deve estar nas partes 1–3.

**Consequência:** com as partes 1–3 seria possível reprocessar tudo com
DADA2 e obter ASVs com sequência para todos os táxons. Isso resolveria a
filogenia do grupo *Legionella*-like e permitiria juntar o piloto de 2014
pela sequência.

## 25. db-RDA e partição de variação — resultados (2026-10-16)

`analysis/06_dbrda.R 2000 799`: uma análise por paisagem, com rarefação a
2000 reads (n = 66–81 patches e 491–529 OTUs). Os blocos são recurso (seed,
mais `patch_age` nas High), predador (*Didinium*, flag do JAE), presas
(log *Paramecium*, log *Colpidium*) e espaço (MEMs por seleção forward, só
quando o teste global é significativo). As frações ambientais foram testadas
por translação toroidal (799 aleatorizações). Arquivos em
`output/phase1/dbrda_*_d2000.csv`.

Frações únicas (R²adj; Hellinger / rCLR):

| Paisagem | Espaço | Recurso | Presas | Predador |
|---|---|---|---|---|
| No_2 | 0,114 / 0,279 (5 e 7 MEMs; p = 0,001) | 0,018 / 0,027 (p = 0,013 / 0,025) | 0,005 / −0,007 | −0,001 / −0,007 |
| No_3 | 0,104 (6 MEMs) / — (global p = 0,093) | 0,012 / 0,057 (p = 0,040 / 0,006) | 0,007 / 0,021 (n.s.) | 0,010 (p = 0,083) / −0,010 |
| High_2 | — (global p = 0,64 / 0,69) | 0,018 / 0,018 (p = 0,035 / 0,13) | 0,006 / 0,010 (n.s.) | 0,011 / 0,021 (p = 0,064 / 0,075) |
| High_3 | — (global p = 0,14 / 0,53) | 0,097 / 0,220 (p = 0,001) | 0,049 / 0,115 (p = 0,004 / 0,003) | 0,005 / 0,023 (p = 0,21 / 0,11) |

- **High, seed vs. idade do patch:** em High_3 a idade domina (fração única
  0,064 / 0,193, p = 0,001) sobre o seed (0,034 / 0,029). Em High_2 só o seed
  aparece, e só com Hellinger (0,014, p = 0,039).
- **Efeito do *Didinium* mediado pelas presas:** como o efeito total é
  ≈ 0, a razão "mediada" sai negativa ou maior que 1. Não é interpretável.
- **MEMs com e sem toro (todos os MEMs positivos, sem seleção):** sem toro
  dão R²adj maior nas No (0,15 vs. 0,11 em No_2 / Hellinger). Nas High a
  diferença é pequena e o R² fica próximo de zero.
- **Translação toroidal vs. permutação livre:** a translação é mais
  conservadora. Em High_3 / rCLR, o predador dá p = 0,106 por translação e
  0,029 por permutação.

**Leitura descritiva (n = 2 paisagens por nível de distúrbio, então não é
teste de efeito do distúrbio):**

- Sem distúrbio, a composição tem forte estrutura espacial e um efeito
  pequeno e consistente do recurso.
- Com distúrbio, a estrutura espacial desaparece. Em High_3, recurso
  (sobretudo a idade do patch) e presas explicam mais.
- O *Didinium* não tem efeito direto detectável em nenhuma paisagem.
- A leitura da idade do patch depende de como os patches perturbados foram
  repostos (pergunta ainda aberta com o George, seção 18).

## 26. Queda do app e reagendamento (2026-10-16, noite)

O app do Claude travou por volta das 18:54 e matou os jobs lançados a partir
da sessão:

- o `nohup` do modelo de dois níveis, que dormia até as 22:00;
- a CV espacial em 4 folds (`analysis/12`), ainda no fold 1.

A db-RDA já tinha terminado.

- **Modelo de dois níveis:** reagendado para as 22:00 com os mesmos
  parâmetros (250 / 100 / 2500 / 4 cadeias), via
  `output/models/run_2lev_tonight.sh`, desacoplado (PPID 1). Os diagnósticos
  (`analysis/10`) rodam em seguida.
- **Checagem automática:** `output/models/check_2lev_when_done.sh` espera a
  linha de saída do log e roda `analysis/15_hmsc_2lev_check.R`. O relatório
  sai em `output/phase1/hmsc/hmsc_m2_pa_2lev_s250_t100_tr2500_c4_check.md`,
  com convergência por nível, fatores, α por fator, ajuste, WAIC e partição
  de variância.
- **CV espacial:** por decisão do Diogo, só volta a rodar depois que o
  modelo de dois níveis convergir, e sobre esse modelo.

## 27. Modelo de dois níveis — resultado (2026-10-17)

A rodada começou às 22:00 de 16/10 e levou 33,4 min (`analysis/14`;
250 amostras / thin 100 / 2500 de transient / 4 cadeias; nf = 2 espaciais
e 3 não espaciais). A checagem automática (`analysis/15`) rodou às 22:41.

**Não convergiu:**

| Grupo | R-hat mediana | R-hat máx. | % R-hat > 1,1 |
|---|---|---|---|
| Beta | 1,01 | 1,57 | 18% |
| Omega, nível espacial | 2,38 | 6,61 | 97% |
| Omega, nível não espacial | 2,12 | 6,18 | 96% |

O ESS é alto (mediana ~900). Logo, as cadeias misturam bem dentro de si,
mas cada uma ficou num modo diferente.

**α por fator do nível espacial (média por cadeia):**

- fator 1: 0 / 3,09 / 0 / 0;
- fator 2: 0 / 0 / 0 / 3,09.

Em três cadeias o "nível espacial" ficou com α = 0, ou seja, virou um
segundo nível não espacial. Os dois níveis são então intercambiáveis, e
cada cadeia reparte a codistribuição entre eles de um jeito. É a mesma não
identificabilidade da seção 22, agora visível como multimodalidade entre
cadeias.

- O WAIC (179,6, contra ~188,6 dos modelos de um nível) e a partição de
  variância (espaço 0,36, não espacial 0,46) **não são interpretáveis**,
  porque vêm de cadeias não convergidas.
- O ajuste in-sample é igual ao do modelo de um nível (AUC mediana 0,90;
  Tjur R² 0,41).

## 28. Dois níveis com grade de α sem zero — resultados (2026-10-17)

Duas rodadas em paralelo (`analysis/14 250 100 2500 4 <grade> 1 2`): nível
espacial com 1 fator e α > 0, nível não espacial com 2 fatores.

| Grade | Convergência | α (média por cadeia) | WAIC | Fixo | Espaço | Não espacial |
|---|---|---|---|---|---|---|
| `fine` (0,5–12, passo 0,5) | **ok**: Beta, os dois Omega e α com R-hat máx. ≤ 1,04; ESS q05 ≥ 730 | 1,40 / 1,44 / 1,42 / 1,43 | 188,59 | 0,267 | 0,234 | 0,499 |
| `defpos` (3,09–309) | **falhou**: Beta 23%, Omega 87–93% com R-hat > 1,1 | 3,09 em todas as cadeias (limite inferior) | 188,78 | — | — | — |

**Diagnóstico:**

- Com a grade `fine`, o α é estimado no interior da grade (≈ 1,4
  espaçamentos de patch) e é igual nas 4 cadeias. **A separação fica
  identificável** quando o nível espacial não pode virar α = 0 e a grade
  cobre escalas curtas.
- Com a grade `defpos`, o α fica preso no menor valor permitido. Isso indica
  que a escala real é menor que 3,09: a grade padrão do Hmsc é grossa demais
  para este reticulado, e as cadeias não convergem.
- O WAIC é praticamente igual em todos os modelos (~188,6), como na seção 22.
- O ajuste in-sample também é igual (AUC mediana 0,87; Tjur R² 0,36).

**Pendente antes de interpretar:** checar se a partição da grade `fine` é
robusta a outra grade que também cubra α ≈ 1,4 (mais fina e mais ampla).

## 29. Robustez da grade `fine`: grade `logwide` (2026-10-17)

Grade com 30 valores log-espaçados de 0,25 a 50, peso uniforme; os demais
parâmetros são iguais aos da seção 28. A rodada levou 17,3 min, com WAIC de
188,69. **Não convergiu:**

- Beta: 11% dos R-hat > 1,1;
- Omega: 86–89% dos R-hat > 1,1;
- α: R-hat 4,4.

O motivo aparece cadeia por cadeia:

| Rodada / cadeia | α médio (faixa) | Fixo | Espaço | Não espacial |
|---|---|---|---|---|
| `fine`, cadeias 1–4 | 1,40–1,44 (1,0–2,0) | 0,266–0,268 | 0,233–0,235 | 0,497–0,501 |
| `logwide`, cadeias 1–3 | 1,27–1,30 (0,9–1,87) | 0,268–0,296 | 0,228–0,242 | 0,462–0,504 |
| `logwide`, cadeia 4 | 0,52 (0,30–0,75) | 0,266 | 0,130 | 0,604 |

**Diagnóstico:**

- O **modo principal** se repete nas duas grades: α ≈ 1,3–1,4 espaçamentos
  de patch, espaço ≈ 0,23, não espacial ≈ 0,50 e fixo ≈ 0,27.
- Há um **segundo modo de escala muito curta**: α ≈ 0,5, abaixo do
  espaçamento entre vizinhos. A correlação entre vizinhos fica em
  exp(−1/0,52) ≈ 0,15, então o fator é quase não espacial e a fração
  espacial cai para 0,13. É a mesma troca entre espaço e codistribuição,
  agora perto de α → 0.
- A grade `fine` só não visitou esse modo porque o passo dela de 1,0 para
  0,5 é grosso.
- **Robusto entre grades e modos:** fração fixa (0,27–0,30), aleatório total
  (~0,73) e ajuste in-sample.
- **Não robusto:** a divisão do aleatório. O espaço fica entre 0,13 e 0,24
  conforme o modo, e a codistribuição é sempre a maior parte.

## 30. Correção: WAIC do Hmsc e PSIS-LOO (2026-10-17)

**Escala.** O `Hmsc::computeWAIC()` (v3.3.7, conferido no código-fonte)
devolve a **média por unidade amostral** de (−lppd_i + p_waic_i): o
log-likelihood de cada sítio somado sobre os OTUs, condicional aos fatores
latentes do próprio sítio. Na escala total, as diferenças de 0,1–0,2 citadas
nas seções 22, 28 e 29 correspondem a ~30–60 unidades de elpd (n = 290).
**A afirmação "o WAIC é praticamente igual entre modelos" está errada** e
fica retirada.

**PSIS-LOO** (`analysis/16_hmsc_loo.R`): reconstrói o log-likelihood
pontual (draw × sítio, probit) a partir dos posteriors salvos. A validação
confere: WAIC total / 2n = 188,5499, igual ao `computeWAIC()`. Resultado para
S1:

- elpd_loo = −54 102 (EP 597), com p_loo ≈ 3 787 e p_waic ≈ 4 364;
- **Pareto k > 0,7 em 290 de 290 sítios** (k > 1 em 283; k máx. 3,2).

**Consequência:** o leave-one-site-out condicional aos fatores latentes não
é aproximável por importance sampling. Cada sítio tem seus próprios valores
de Eta, informados pelas ~500 observações do próprio sítio, e retirá-lo
muda muito o posterior. O WAIC falha pelo mesmo motivo, só que sem avisar.
**Nenhuma comparação por WAIC das seções 22, 28 e 29 é válida.**

## 31. PSIS-LOO integrado — resultados (2026-10-17)

`analysis/17_hmsc_loo_integrated.R 50 1000`: 200 draws por modelo, um
núcleo, ~11–15 min por modelo. A densidade preditiva de cada sítio é
integrada sobre os fatores latentes dele, sem usar y_i. Seguindo o
*integrated importance sampling* de Li et al. (2016), os fatores não
espaciais são integrados sobre N(0, 1) e os espaciais sobre a condicional
gaussiana dado o resto da paisagem, via matriz de precisão, como na
expressão de LOO gaussiano de Bürkner et al. (2021). É a likelihood marginal
de Merkle et al. (2019). A integral é estimada por importance sampling com
uma proposta t (df = 5) centrada no posterior de Eta por cadeia; o erro de
MC mediano é 0,05 por sítio (q95 de 0,11–0,15).

| Modelo | elpd_loo (EP) | p_loo | Pareto k > 0,7 | Δelpd vs. melhor (EP) |
|---|---|---|---|---|
| S1 (um nível, α = 1,5) | −55 249 (595) | 3 020 | 284 / 290 | 0 |
| Principal de um nível, nf = 3 | −55 277 (592) | 2 991 | 283 / 290 | −28,5 (22,3) |
| `fine` (dois níveis) | −55 293 (593) | 3 046 | 285 / 290 | −44,2 (23,1) |
| S0 (sem espaço) | −55 349 (590) | 3 009 | 281 / 290 | −100,2 (26,7) |

**O PSIS continua falhando mesmo integrado:** k > 1 em 234–247 sítios.
Integrar os fatores latentes não resolve, porque o p_loo de ~3 000 vem dos
parâmetros por OTU (Beta e Lambda: ~500 OTUs × ~12 parâmetros). Cada sítio
contribui com uma observação para cada OTU, então retirar um sítio muda
sensivelmente o posterior de milhares de parâmetros. **Os elpd e as
diferenças acima não são confiáveis** e não servem para escolher modelos.

**Consequência:**

- A comparação preditiva entre modelos exige K-fold exato (reajuste), com
  log-densidade preditiva nos sítios retirados.
- A CV espacial (`analysis/12`) já gera as predições por draw. A partir
  delas dá para calcular o elpd por sítio, mas cada modelo comparado custa
  um ajuste por fold (~2 h por modelo).

**Referências (verificadas via Crossref):**

- Li L, Qiu S, Zhang B, Feng CX (2016) Approximating cross-validatory
  predictive evaluation in Bayesian latent variable models with integrated
  IS and WAIC. *Statistics and Computing* 26:881–897.
  doi:10.1007/s11222-015-9577-2
- Merkle EC, Furr D, Rabe-Hesketh S (2019) Bayesian comparison of latent
  variable models: conditional versus marginal likelihoods. *Psychometrika*
  84:802–829. doi:10.1007/s11336-019-09679-0
- Bürkner P-C, Gabry J, Vehtari A (2021) Efficient leave-one-out
  cross-validation for Bayesian non-factorized normal and Student-t models.
  *Computational Statistics* 36:1243–1261. doi:10.1007/s00180-020-01045-4

## 32. CV espacial: updater GammaEta nos reajustes (2026-10-17)

A CV do modelo `fine` começou às 14:21 e ainda estava no fold 1 às 17:46.
O perfil de um teste mínimo mostrou que 99,9% do tempo ia para
`updateGammaEta`. O `sampleMcmc()` desliga esse updater por padrão
(`updater = list(Gamma2 = FALSE, GammaEta = FALSE)`), mas o
`computePredictedValues()` repassa `updater = list()` aos reajustes, o que o
religa. Resultado: ~7 s por iteração contra ~0,07 s, cerca de 100× mais
lento. É provavelmente também a causa das mais de 11 h no fold 1 da CV
antiga, que tinham sido atribuídas à concorrência de CPU (seção 22).

**Correção:** `analysis/12` passa o updater padrão explicitamente. No teste
mínimo, 2 reajustes mais as predições caíram de > 550 s para 1,9 s. A CV foi
relançada em `output/models/run_cv_fine.sh`; o log da rodada interrompida
ficou em `output/models/hmsc_cv4_fine_slow_killed.log`.

## 33. CV espacial em 4 folds do modelo `fine` — resultados (2026-10-17)

Relançada às 17:59 com o updater corrigido (seção 32); levou 47,8 min.
Foram 466 OTUs (prevalência > 0,1) e 290 sítios. Cada fold retira um
quadrante 5 × 5 de cada paisagem.

| Métrica | In-sample: mediana (q05–q95) | CV: mediana (q05–q95) |
|---|---|---|
| AUC | 0,873 (0,772–0,969) | 0,629 (0,494–0,791) |
| Tjur R² | 0,363 (0,165–0,617) | 0,046 (−0,002–0,153) |

- AUC preditivo > 0,7 em 22% dos OTUs e < 0,5 em 6%.
- A queda é parecida em todas as faixas de prevalência; a correlação entre
  AUC_cv e prevalência é de 0,07.

**Diagnóstico (sem interpretação ecológica ainda):**

- A maior parte do ajuste in-sample vem dos fatores latentes do próprio
  sítio. Em sítios novos, os fatores não espaciais não carregam informação.
- O fator espacial tem alcance curto (α ≈ 1,4 espaçamentos de patch), então
  pouco se propaga para o interior de um bloco 5 × 5 retirado.
- A predição fora da amostra é, portanto, essencialmente a dos efeitos
  fixos (paisagem, seed, *Didinium*, presas, borda): fraca, mas acima do
  acaso para a maioria dos OTUs.
- Isso é coerente com a fração fixa de ~0,27 da partição de variância.

**Pendente:** para saber se o componente espacial melhora a predição fora
da amostra, falta rodar a mesma CV no S0 (sem espaço, ~50 min) e comparar
AUC, Tjur R² e elpd por sítio a partir das predições por draw.

## 34. CV espacial dos modelos de um nível S0 e S1 — comparação fora da amostra (2026-10-17)

Mesma partição e mesmas configurações da seção 33. S0 (sem espaço, α = 0)
levou 126 min e S1 (espacial de um nível, prior de α da seção 23) 134 min,
rodando em paralelo. A comparação usa `analysis/18_hmsc_cv_compare.R`, com
a `fine` (dois níveis) como referência. O elpd é o K-fold exato por sítio
(log da média, sobre os draws, da verossimilhança conjunta dos 466 OTUs).

| Modelo | elpd_cv | Δelpd vs `fine` (SE) | AUC_cv mediano | Tjur_cv mediano | AUC > 0,7 |
|---|---|---|---|---|---|
| `fine` (dois níveis) | −59 049 | 0 | 0,629 | 0,046 | 22% |
| S0 (sem espaço) | −59 041 | +8 (74) | 0,603 | 0,030 | 15% |
| S1 (espacial, um nível) | −59 125 | −76 (95) | 0,619 | 0,050 | 22% |

Diferenças pareadas por OTU:

- `fine` − S0: AUC maior em 79% dos OTUs (mediana +0,013); o ganho aparece
  em todas as faixas de prevalência (69–84% dos OTUs).
- S1 − S0: AUC maior em 59% dos OTUs (mediana +0,009).
- `fine` − S1: praticamente empate (51% dos OTUs; mediana +0,001).

Por paisagem, as diferenças de elpd entre os modelos (S0 − `fine`) vão de
−76 (SE 39) em No_2 a +67 (SE 39) em High_3, todas dentro de ~2 SE.

**Leitura (diagnóstica):**

- Na verossimilhança conjunta por sítio não há diferença detectável entre
  os três modelos: |Δelpd| < 1 SE.
- Na discriminação por OTU, os modelos espaciais ganham do S0 de forma
  consistente, mas pequena (~0,01–0,03 de AUC). Os OTUs não são
  independentes, então a proporção de OTUs melhores não é um teste formal.
- O espaço melhora o ranqueamento dos sítios dentro de cada OTU, mas não a
  calibração conjunta. Uma explicação provável (não testada) é que o fator
  espacial, de alcance curto, desloca as probabilidades de todos os OTUs na
  mesma direção perto da borda do bloco retirado, o que ajuda no AUC e é
  compensado por erros correlacionados no elpd conjunto.
- Conclusão operacional: o componente espacial não melhora a predição fora
  da amostra de forma robusta. A escolha entre `fine` e S1 continua apoiada
  na convergência e na partição de variância (seções 27–29), e não em
  desempenho preditivo.

## 35. Estrutura interna e efeitos fixos da `fine` (2026-10-17)

Pós-processamento da `fine` (convergência ok, seção 28), sem reajuste:
`analysis/11` (partição por OTU e por sítio, generalizada para dois níveis)
e `analysis/19` (Betas, sítios e OTUs).

**Bug corrigido no `analysis/11`:** as linhas de `Eta` estão na ordem dos
níveis do fator (alfabética), não na dos sítios; o script não mapeava pelo
`m$Pi`. A partição por OTU não muda (usa só `Lambda`), mas a partição por
sítio dos modelos de um nível estava desalinhada. Os quatro modelos foram
recalculados. A média exploratória da seção 16 quase não muda (fixo 0,243;
espacial 0,396; não espacial 0,361), mas os valores por sítio antigos não
devem ser usados. Os scripts 16 e 17 já usavam o `m$Pi`.

### Efeitos fixos (Q1, Q2)

OTUs com suporte posterior > 0,95 de efeito positivo ou negativo, de 466.
Sob a hipótese nula, ~23 OTUs passariam em cada direção (5% por cauda).

| Termo | Positivo | Negativo | Mediana da média posterior |
|---|---|---|---|
| Seed | 225 | 1 | 0,28 |
| *Colpidium* | 56 | 0 | 0,06 |
| *Paramecium* | 7 | 35 | −0,03 |
| Borda | 39 | 0 | 0,07 |
| *Didinium* | 29 | 0 | 0,10 |

- Seed tem efeito amplo e quase sempre positivo (Q2).
- As presas têm efeito acima do esperado ao acaso, em direções opostas:
  *Colpidium* positivo e *Paramecium* negativo.
- *Didinium*, com as presas no modelo, fica perto do nível do acaso. O
  teste da cascata (Q1) depende do modelo sem presas (M1a), em ajuste.

### Sítios (Q4)

Frações por sítio (desvios quadráticos do preditor linear; médias sobre a
posterior). As regressões são descritivas: os sítios são espacialmente
dependentes e os ICs são otimistas.

| Paisagem | Fixo | Espacial | Não espacial |
|---|---|---|---|
| No_2 | 0,16 | 0,37 | 0,47 |
| No_3 | 0,28 | 0,28 | 0,44 |
| High_2 | 0,26 | 0,43 | 0,31 |
| High_3 | 0,29 | 0,45 | 0,26 |

- Nas paisagens High, a fração espacial cai com a idade do patch (−0,05 por
  semana; IC 95% −0,08 a −0,02) e a não espacial sobe (+0,04; 0,02 a
  0,06). Isso vai na direção da predição Q4: patches recém-defaunados são
  mais "espaciais".
- *Didinium* não aumenta a fração fixa (0,25 contra 0,24); a predição Q4
  para *Didinium* não se sustenta.
- Seed aumenta um pouco a fração fixa (+0,05; 0,01 a 0,09).
- Borda: fração espacial um pouco menor (−0,05; −0,12 a 0,01).
- **Ressalva:** a divisão entre espaço e codistribuição não é identificável
  de forma robusta (seção 29). O gradiente com a idade do patch precisa ser
  confirmado na `logwide` antes de ser interpretado.

### OTUs (Q5)

| Prevalência | n | Fixo total | Espacial | Não espacial |
|---|---|---|---|---|
| 0,1–0,2 | 64 | 0,39 | 0,23 | 0,38 |
| 0,2–0,4 | 138 | 0,26 | 0,33 | 0,42 |
| 0,4–0,6 | 121 | 0,25 | 0,20 | 0,56 |
| 0,6–1 | 143 | 0,24 | 0,17 | 0,58 |

- Os OTUs prevalentes são dominados pela codistribuição (Spearman da fração
  não espacial com a prevalência: 0,26), como previsto.
- Os OTUs raros **não** são os mais espaciais: o pico está na faixa de
  0,2–0,4, e os mais raros têm a maior fração fixa (sobretudo paisagem).
  A predição Q5 se sustenta só em parte.
- O grupo *Legionella*-like ainda não foi separado; para isso falta juntar a
  taxonomia.

## 36. Teste da cascata (Q1): M1a sem presas contra a `fine` (2026-10-17)

M1a: a `fine` sem `paramecium` e `colpidium`, com 6 cadeias (mesmo
250/100/2500); levou ~20 min. Script `output/models/run_2lev_noprey.sh`,
comparação em `analysis/20_hmsc_cascade.R`.

**Convergência:** o modelo como um todo **não converge**. Os Omega dos dois
níveis e 15% dos Beta têm R-hat > 1,1. É a mesma bimodalidade de α da
`logwide` (seção 29): as cadeias 4 e 5 ficaram em α = 0,5, as cadeias 1, 2
e 6 em ≈ 1,4, e a cadeia 3 alternou. O coeficiente de *Didinium*, porém,
convergiu (R-hat máx. 1,07, nenhum > 1,1; médias por cadeia com correlação
≥ 0,98). A comparação abaixo usa só esse coeficiente; a partição de
variância do M1a não deve ser usada.

| | M1a, efeito total (sem presas) | `fine`, efeito direto (com presas) |
|---|---|---|
| OTUs com suporte > 0,95 (+ / −) | 62 / 2 | 29 / 0 |
| Mediana por OTU de β | 0,135 | 0,100 |
| Média de \|β\| sobre OTUs (IC 95%) | 0,184 (0,146–0,232) | 0,169 (0,136–0,215) |
| Fração de variância de *Didinium* | 0,011 | 0,008 |

Sob a hipótese nula, ~23 OTUs passariam em cada direção.

- Por OTU, o efeito encolhe em 65% dos OTUs ao entrar com as presas
  (mediana do encolhimento 0,034; correlação total-direto de 0,85). Nenhum
  OTU tem encolhimento individual com |z| > 2.
- Dos 29 OTUs com efeito total claro (|z| > 1,96), só 6 mantêm o efeito
  direto.
- O encolhimento se concentra nos OTUs menos prevalentes (mediana de
  0,09 para 0,02 na faixa de 0,1–0,2); nos de prevalência > 0,6 não há
  encolhimento.

**Leitura:**

- Há um efeito total de *Didinium* fraco e positivo, um pouco acima do
  acaso (62 OTUs contra ~23 esperados), e parte dele passa pelas presas.
  Isso é consistente com a cascata prevista em Q1.
- O efeito é pequeno, tanto na partição (~1%) quanto na média de |β|, e
  os ICs da média de |β| dos dois modelos se sobrepõem. A db-RDA (seção 25)
  também deu efeito de *Didinium* ≈ 0. Conclusão: um sinal de cascata
  fraco, não um efeito estrutural forte.
- **Ressalvas:**
  - O método de diferença entre modelos não é colapsável em probit: ao
    entrar com as presas, a escala latente muda. Aqui as presas explicam
    ~3% da variância, então o viés deve ser pequeno, mas não foi corrigido.
  - *Didinium* é uma flag observacional (população estabelecida), não um
    tratamento, e se confunde com a paisagem e com a inoculação.
  - n = 2 paisagens por nível de distúrbio.

## 37. Robustez da estrutura interna: `logwide` (2026-10-17)

`analysis/11` e `analysis/19` na `logwide` (seção 29). Ela não converge:
3 cadeias estão no modo principal e uma em α ≈ 0,5. Por isso funciona
como teste de sensibilidade, com a posterior misturando os dois modos.

**Sítios, nas paisagens High:**

| Fração ~ idade do patch | `fine` | `logwide` |
|---|---|---|
| Espacial | −0,051 (−0,077 a −0,024) | −0,034 (−0,053 a −0,016) |
| Não espacial | +0,037 (0,016 a 0,058) | +0,021 (0,007 a 0,036) |
| Fixa | +0,013 (−0,004 a 0,031) | +0,013 (−0,005 a 0,030) |

- O gradiente com a idade do patch se mantém nas duas grades, com a mesma
  direção e ICs que não cruzam zero. A magnitude cai cerca de um terço na
  `logwide`, porque o modo de α curto passa parte do espaço para a
  codistribuição.
- O efeito de *Didinium* e o de seed sobre as frações também se repetem.
- Por paisagem, a fração espacial cai nas High (0,43–0,45 → 0,35–0,37) e
  a não espacial sobe; a ordem entre paisagens e a fração fixa não mudam.

**OTUs:** o padrão por prevalência se repete: pico espacial na faixa de
0,2–0,4 (0,27 contra 0,33) e codistribuição crescente com a prevalência
(0,40 → 0,59).

**Conclusão:** o gradiente da fração espacial com a idade do patch (Q4) e
o padrão por prevalência (Q5) são robustos à grade de α. Os valores
absolutos das frações espacial e não espacial não são, e devem ser
reportados como faixa, como já combinado para a partição média. As
ressalvas da seção 35 continuam valendo: regressões descritivas, ICs
otimistas e n = 2 paisagens High.

## 38. Grupo *Legionella*-like (Q5) e relatório da Fase 1 (2026-10-17)

**Legionella-like:** são 28 OTUs (gênero *Legionella* no RDP ou LCA
*Legionella* no SILVA), com mediana de 51% das leituras por amostra. Desses,
25 têm prevalência bruta > 0,9 e ficam fora da janela do modelo PA
(0,1–0,9). Só 3 membros marginais entram: OTU_000267 é dominado por
paisagem e presas, e OTU_000464 e OTU_000487 por codistribuição. A predição
Q5 para esse grupo **não pode ser testada com o modelo PA**. Ela exige o
modelo de abundância: 24 dos 28 OTUs estão entre os 150 mais abundantes de
`Y_ab`. Esse modelo ainda não foi ajustado.

**Relatório:** `analysis/21_phase1_report.qmd`, compilado em
`output/21_phase1_report.html` (autocontido). Em inglês, lê só objetos
salvos e apresenta os diagnósticos antes dos resultados. As referências
foram conferidas no Crossref; o DOI final de Leibold et al. (2022) é
10.1111/oik.08618. Não enviar aos coautores sem confirmação.

## 39. Itens pendentes do plano inicial: pós-processamento (2026-10-17, noite)

Scripts `analysis/22_phase1_extras.R` (saídas em `output/phase1/extras/`) e
`analysis/23_site_shares_brms.R`. Nada exigiu reajuste do Hmsc.

**Checagem preditiva posterior (`fine`):**

| Checagem | In-sample | CV espacial |
|---|---|---|
| Prevalência por OTU dentro do IP 95% | 100% | 78,5% |
| Riqueza por patch dentro do IP 95% | 100% | 87,9% |
| Correlação riqueza observada × simulada | 0,995 | 0,27 |

A checagem in-sample é trivial: os fatores latentes do próprio patch
reproduzem os dados. Fora da amostra, os intervalos ficam estreitos demais
(cobertura abaixo de 95%) e a riqueza dos patches novos é mal prevista.
Isso é coerente com a seção 33.

**Descritores dos patches contra as frações por sítio** (Spearman, média
dentro das paisagens): todos |ρ| ≤ 0,21. A fração não espacial sobe com o
LCBD (0,21), e a fixa cai com a riqueza (−0,18) e sobe com a unicidade
ambiental (0,16).

**Regressão beta em `brms` das frações por sítio.** Priors explícitos:
b ~ N(0, 1), Intercept ~ t(3, 0, 2,5), phi ~ Gamma(2, 0,1).
- **CAR:** o `escar` não misturou (E-BFMI < 0,3; R-hat até 1,32 em `sdcar`
  e `phi`; posterior de `car` ≈ prior). O `icar` foi pior (`sdcar` → 0,
  todas as transições no limite de treedepth). Nas duas formas, o termo CAR
  não se identifica frente ao `phi`.
- **Modelo adotado:** sem CAR. R-hat ≤ 1,003, ESS ≥ 2700 e nenhuma
  divergência. Moran nos resíduos, por paisagem: 16 de 18 testes
  com p > 0,07; a exceção é a fração não espacial em High_3 (I = 0,17,
  p = 0,04).
- **Resultados (logit, por desvio-padrão do preditor, IC 95%):**
  - High, idade do patch: espacial −0,43 (−0,63 a −0,23); não espacial
    +0,29 (0,10 a 0,48); fixa +0,14 (−0,01 a 0,30). Confirma a seção 35 com
    um modelo adequado à escala.
  - High, riqueza: espacial +0,41 (0,16 a 0,66); fixa −0,35 (−0,55 a −0,15).
  - Todas as paisagens: riqueza → fixa −0,14 (−0,26 a −0,01); LCBD →
    espacial −0,14 (−0,29 a −0,01). *Didinium* e seed sem efeito claro.
- **Pressuposto violado:** a fração espacial observada é **bimodal** (picos
  em ~0,1 e ~0,7) dentro de cada paisagem, e a checagem preditiva da beta não
  reproduz isso. A fração fixa se ajusta razoavelmente. A causa provável é
  mecânica: com um único fator espacial, a fração de um sítio depende de
  |η_i|, que é ≈ 0 onde a superfície latente cruza o zero. A fração
  espacial por sítio reflete, em parte, a forma da superfície. Os
  resultados sobre ela são tentativos.

**Partição por OTU:**
- Abundância relativa média: nenhuma relação (|ρ| < 0,08).
- Filo: Planctomycetes (n = 26) e Acidobacteria (n = 10) têm pouca fração
  espacial (0,08–0,09) e muita codistribuição (0,67–0,75); Proteobacteria
  (n = 306) fica na média. É descritivo.

**Confundimento espacial (`fine` × S0, sem espaço):** a correlação das
médias posteriores dos Betas é ≥ 0,994 em todos os termos, com inclinação
de 0,93–1,01. Com espaço, menos OTUs têm suporte > 0,95: *Didinium* 43 → 29,
borda 55 → 39, High_3 175 → 135. O espaço aumenta a incerteza, mas não muda
as estimativas (cf. Hui et al. 2024).

**db-RDA pooled** (`land_id` condicionante, permutações dentro da paisagem,
efeitos marginais):

| Termo | Hellinger: F (p) | rCLR: F (p) |
|---|---|---|
| Seed | 4,60 (0,001) | 2,03 (0,13) |
| *Paramecium* | 3,93 (0,001) | 4,95 (0,012) |
| *Colpidium* | 1,28 (0,19) | 0,19 (0,88) |
| *Didinium* | 0,80 (0,66) | 0,39 (0,70) |
| Borda | 1,58 (0,09) | 2,43 (0,08) |

R²adj do modelo de 0,02 (Hellinger) e 0,01 (rCLR).

**Correção MSR (Clappe et al. 2018) da fração ambiental**, por paisagem
(Hellinger; ambiente = seed, *Didinium*, presas, mais idade nas High;
espaço = todos os MEMs positivos):

| Paisagem | Ambiente total → MSR | Ambiente único → MSR | p (MSR) |
|---|---|---|---|
| No_2 | 0,036 → 0,035 | 0,013 → 0,007 | 0,015 |
| No_3 | 0,030 → 0,026 | 0,017 → 0,004 | 0,065 |
| High_2 | 0,030 → 0,029 | 0,034 → 0,016 | 0,05 |
| High_3 | 0,177 → 0,177 | 0,113 → 0,064 | 0,005 |

A correção quase não muda a fração ambiental total, mas reduz a única pela
metade. High_3 continua sendo a paisagem com o ambiente mais forte.

**Bactérias × protistas** (mesma partição recurso / espaço com todos os MEMs
positivos; os protistas são as contagens de *Paramecium*, *Colpidium* e
*Didinium* na semana 6, Hellinger). Descritivo:

| Paisagem | Bactérias: recurso / espaço | Protistas: recurso / espaço |
|---|---|---|
| No_2 | 0,02 / 0,08 | 0,31 / 0,01 |
| No_3 | 0,02 / 0,14 | 0,01 / 0,25 |
| High_2 | 0,00 / 0,01 | 0,08 / 0,04 |
| High_3 | 0,10 / 0,09 | 0,06 / 0,03 |

Esses valores não são os do JAE (outra seleção de MEMs e outra matriz de
protistas); servem só para comparar as duas comunidades com o mesmo método.

## 40. Variantes do modelo de dois níveis (M4, M3 e sensibilidades)

Scripts `analysis/24_hmsc_variants.R` (ajustes) e
`analysis/25_hmsc_variants_compare.R` (resumo; saídas em
`output/phase1/extras/variants_*.csv`). Mesma estrutura aleatória, grade
alpha "fine" e MCMC do modelo principal.

**Nenhuma variante convergiu.** Em todas, as cadeias ficaram presas em
modos diferentes da escala espacial discreta (alpha ≈ 0,5, 1,0 ou 1,4):
R-hat de alpha 1,7–11,6; 75–99 % dos pares de Omega com R-hat > 1,1;
Beta com 2–28 % dos parâmetros > 1,1. No modelo principal as quatro cadeias
caíram no mesmo modo (alpha ≈ 1,4), por isso ele passou nos diagnósticos.
**Consequência para o modelo principal:** a convergência dele não exclui
os outros modos. Tudo o que depende do fator espacial (fração espacial na VP,
partição por sítio, gradiente com a idade da mancha) fica condicionado a
alpha ≈ 1,4. O resultado com logwide (seção 37) atenua, mas não elimina,
esse problema.

**Os efeitos fixos não dependem do modo.** Por cadeia, a correlação das
médias posteriores de Beta com o modelo principal é ≥ 0,95 para todos os
termos comuns, tanto nas cadeias em alpha 0,5 quanto em 1,0 ou 1,4. As
exceções são esperadas: M4, que usa outro subconjunto, e *Didinium* em
s_didcount, que é outra covariável. As cadeias de uma mesma variante
concordam entre si. A VP e as associações residuais (Omega) não são
interpretáveis com as cadeias misturadas.

| Variante | Resultado (efeitos fixos; OTUs com suporte > 0,95) |
|---|---|
| s_nopilot | robusto: r ≥ 0,97 em todos os termos; seed 209 vs 226, *Didinium* 40 vs 29 |
| s_didcount | contagem de *Didinium* (log1p) vs flag: r = 0,30; 11 vs 29 OTUs. Os demais termos não mudam (r ≥ 0,96) |
| s_rowbatch | a linha (x) leva 7,5 % da VP; seed cai de 226 para 138 OTUs e *Didinium* de 29 para 9 (r 0,97 e 0,93). Há confundimento parcial com lote/linha |
| M4 (High, + idade) | idade da mancha: 5 OTUs +, 9 −, 2,8 % da VP. A comparação com o principal (r 0,53–0,85) mistura subconjunto e modelo |
| M3 (protistas como respostas) | correlação residual total: *Colpidium* 74 + / 12 −; *Paramecium* e *Didinium* 0. No nível "sample", *Colpidium* 10 / 2. A associação não se relaciona ao teste de cascata (r 0,04–0,12). **Não convergiu** |

Pendente: reajustar com alpha fixo (p. ex., um ajuste por modo, 0,5 / 1,0 /
1,4, comparados por WAIC ou CV) ou com mais cadeias, para resolver a
multimodalidade, e só então interpretar a VP e o Omega das variantes. Isso
também vale para o modelo principal.

## 41. Alpha fixo (0,5 / 1,0 / 1,5) no modelo principal (2026-10-18)

Modelo principal de dois níveis (fine, nf 1 + 2), refeito com alpha fixo em
cada um dos três valores que as cadeias visitam (`analysis/14`, grade
`a<valor>`). **Fixar alpha não resolve.** O Omega continua sem convergir
(86–99 % dos pares por nível com R-hat > 1,1). Com alpha fixo em 1,0 e 1,5,
o Beta também falha (9 % e 17 % dos parâmetros > 1,1). O WAIC é praticamente
igual nos três (188,49 / 188,66 / 188,65), então os dados não distinguem
os valores de alpha.

Omega total (os dois níveis somados) e fração residual no nível espacial
(traço de ΛᵀΛ do nível "space" sobre o total) por cadeia:

| Ajuste | Omega total: pares com R-hat > 1,1 | Fração espacial por cadeia |
|---|---|---|
| fine (principal) | 0 % | 0,40 0,40 0,41 0,41 |
| alpha 0,5 | 43 % | 0,20 0,39 0,24 0,39 |
| alpha 1,0 | 26 % | 0,27 0,38 0,38 0,38 |
| alpha 1,5 | 20 % | 0,42 0,41 0,41 0,32 |
| s_nopilot (fine) | 48 % | 0,28 0,20 0,19 0,42 |

A multimodalidade está nos fatores latentes, não só em alpha. Para o mesmo
alpha, cadeias diferentes encontram soluções diferentes. Num modo, o fator
espacial único leva ~40 % da variância residual; no outro, ~20–27 %. Nem
mesmo o Omega total coincide entre os modos. O modelo principal convergiu
porque as quatro cadeias caíram no modo de ~40 %.

**Consequências:**
- Os efeitos fixos são robustos (seção 40).
- A divisão entre espaço e codistribuição residual não é identificada pelos
  dados: a fração espacial fica entre ~0,2 e ~0,4 conforme o modo.
- A partição por sítio e o gradiente com a idade da mancha (seções 33–37)
  foram calculados só no modo de ~40 %.
- Isso é coerente com a CV (sem ganho preditivo do espaço) e com a
  seção 22 (falta de identificabilidade com um só nível).

## 42. Modelo principal com 16 cadeias: três modos (2026-10-18)

Modelo `fine` (nf 1 + 2), 16 cadeias, demais configurações iguais
(`hmsc_m2_pa_2lev_s250_t100_tr2500_c16_fine_nf12`, 31 min com 16 núcleos).
As cadeias foram agrupadas pela fração espacial da variância residual
(`analysis/26_hmsc_modes.R`, hclust com corte 0,05), e os scripts 10, 11 e
19 foram rodados em cada modo.

| Modo | Cadeias | alpha | Fração espacial residual | Convergência dentro do modo |
|---|---|---|---|---|
| 1 | 8 | ≈ 1,4 | 0,41 | sim (R-hat ≤ 1,04; um par de Omega 1,12) |
| 2 | 3 | ≈ 1,0 | 0,28 | não: Omega sample 65 % e space 29 % > 1,1 |
| 3 | 5 | 0,5 | 0,19 | não: Omega sample 67 % > 1,1 |

O modelo principal de 4 cadeias usado até aqui é o modo 1 (frações por sítio
com r = 0,9999).

**Robusto entre os modos:**
- Efeitos fixos: correlação das médias de Beta ≥ 0,986 em todos os termos.
  A contagem de OTUs com suporte varia: *Didinium* 30 / 16 / 42; borda
  41 / 68 / 64; seed 219 / 196 / 233.
- Fração fixa média (0,27).

**Não robusto (muda de sinal entre os modos):**
- Fração espacial média por OTU: 0,23 / 0,30 / 0,14.
- **Gradiente com a idade da mancha (High):** no modo 1, a fração espacial
  cai (−0,050/semana) e a não espacial sobe (+0,037). Nos modos 2 e 3,
  ocorre o contrário: espacial +0,023 e +0,014, não espacial −0,034 e −0,026.
- Frações por paisagem: no modo 1, as High são as mais espaciais (0,43–0,45).
  Nos modos 2 e 3, são as menos espaciais (0,12–0,15), o que bate com o
  db-RDA (espaço forte nas No, ausente nas High).
- Fração espacial por sítio: correlação entre modos de −0,25 a −0,44.
- Prevalência (Q5): espacial × prevalência ρ = −0,16 / +0,43 / −0,21.

**Conclusão:** com um fator espacial e dois não espaciais, a divisão entre
espaço e codistribuição não é identificada, nem por OTU nem por sítio. O
resultado principal de Q4 (seção 35) e o padrão de Q5 por prevalência
dependem do modo e não se sustentam. As regressões beta da seção 39 também
foram feitas só no modo 1. O WAIC não distingue os modos (seção 41). Só
ficam como resultado os efeitos fixos, a fração fixa, a fração aleatória
total, a falta de ganho preditivo do espaço (CV) e as análises baseadas em
abundância (db-RDA, MSR).

## 43. Hmsc com MEMs como efeitos fixos: PA e abundância (2026-10-18)

Script `analysis/27_hmsc_mem.R`. O espaço entra como os 5 primeiros MEMs
(maior I de Moran, escalas amplas) da grade 10×10 de cada paisagem, em blocos
por paisagem (20 colunas; `analysis/04`). Há um único nível aleatório não
espacial (2 fatores), e os demais efeitos fixos são os do modelo principal.
MCMC: 8 cadeias, 250/100/2500. Os scripts 10, 11 e 19 foram adaptados: os
MEMs formam o grupo `space_mem`, que no nível do sítio conta como
"spatial"; a prevalência de uma resposta com NA é a proporção de valores
não ausentes.

- **PA:** 466 OTUs, probit (29,5 min).
- **Abundância (AB):** 150 OTUs mais abundantes, log(contagem rarefeita)
  onde presente e NA onde ausente, normal. É a parte de abundância de um
  modelo hurdle (23,4 min; 41 % das células NA).

**Convergência.** Juntando as 8 cadeias, o Omega falha (56–59 % dos pares
com R-hat > 1,1) porque há dois modos dos fatores não espaciais. Mas os
modos são próximos: as correlações residuais médias dos dois modos
correlacionam 0,95–0,96 (PA) e 0,87 (AB). Dentro de cada modo (5 + 3 e
4 + 4 cadeias), tudo converge (R-hat ≤ 1,09). A VP, as frações por sítio e
o efeito da idade são **praticamente idênticos entre os modos**, ao
contrário do modelo com fator espacial latente (seção 42). Com os MEMs,
a parte espacial fica identificada.

| | PA | AB |
|---|---|---|
| Fixos sem espaço (paisagem + seed + *Didinium* + presas + borda) | 0,25 | 0,22 |
| Espaço (MEMs) | 0,20 | 0,37 |
| Codistribuição residual | 0,55 | 0,40 |

**Frações por sítio** (fixa / espacial / não espacial):

| Paisagem | PA espacial | AB espacial |
|---|---|---|
| No_2 | 0,17 | 0,35 |
| No_3 | 0,21 | 0,40 |
| High_2 | 0,17 | 0,27 |
| High_3 | 0,19 | 0,28 |

Na abundância, as paisagens sem distúrbio são mais espaciais, como no
db-RDA. Na PA, o contraste é pequeno.

**Idade da mancha (High)**, efeito por semana com IC 95 %, nos dois modos:
- espacial: +0,005 (n.s.) na PA, +0,007 (n.s.) na AB;
- não espacial: −0,02 (IC toca 0 na PA; < 0 na AB);
- fixa: +0,014 (> 0).

Não há gradiente espacial com a idade. Patches mais velhos têm um pouco
mais de fração ambiental e um pouco menos de codistribuição.

**Efeitos fixos** (OTUs com suporte > 0,95, +/−):
- PA: seed 257/1; *Colpidium* 70/20; *Paramecium* 15/30; *Didinium*
  55/0; borda 19/1. Com os MEMs, *Didinium* tem mais OTUs com suporte
  (55 contra ~30).
- AB (150 OTUs): seed 24/7; *Paramecium* 15/10; *Colpidium* 3/11;
  *Didinium* 2/0. A abundância responde pouco aos efeitos fixos fora a
  paisagem.

**Prevalência (Q5):**
- AB: a fração dos MEMs cai com a prevalência (0,49 → 0,25) e a
  codistribuição sobe (0,27 → 0,55).
- PA: tudo plano (MEMs 0,18–0,24).

**Grupo *Legionella*-like (AB, 24 OTUs, prevalência média 0,96):**
- codistribuição 0,85, MEMs 0,09, fixos 0,06; nas outras 126 OTUs, 0,32 /
  0,43 / 0,26;
- seed aumenta a abundância de 10 dos 24.

O grupo é dominado por codistribuição, como previsto. Ressalva: as
contagens rarefeitas são composicionais, e para os táxons dominantes isso
pode induzir covariação residual.

**Ressalvas:**
- Os 20 MEMs são efeitos fixos avaliados in-sample. A fração espacial pode
  incluir sobreajuste, e não foi feita CV deste modelo.
- A escolha de k = 5 é arbitrária. Pendente: sensibilidade com k = 10 e CV
  espacial.

## 44. CV espacial dos modelos com MEMs (2026-10-18)

Mesma partição em quadrantes (analysis/12; 4 cadeias de cada modelo).
Referência: os mesmos modelos sem MEMs (k = 0, analysis/27; 1 nível
não-espacial, nf = 2, 4 cadeias). PA comparado por elpd K-fold exato
(analysis/18 `--tag=mem`); AB por RMSE e R² por OTU.

Convergência da referência k = 0:
- AB: Beta e Omega R-hat ≤ 1,03.
- PA: Beta R-hat máx. 1,25 (5% > 1,1); Omega não converge (67% > 1,1),
  provavelmente modos dos fatores. As predições médias sobre as cadeias não
  dependem disso.

| modelo (PA) | Δelpd vs k = 0 (SE) | AUC CV mediana | % OTUs melhor |
|---|---|---|---|
| k = 0 | 0 | 0,62 | — |
| k = 5 MEMs | −14 630 (760) | 0,52 | 10% |
| S0, 3 fatores, sem espaço | +1 188 (180) | 0,60 | 28% |
| dois níveis, fine (modo 1) | +1 180 (177) | 0,63 | 53% |

- PA: a perda com MEMs ocorre nas 4 paisagens. AUC in-sample sobe
  0,86 → 0,89, então o gap in-sample/CV aumenta.
- AB: R² CV mediana 0,02 (k = 0) → −0,01 (k = 5); RMSE piora em 96% das
  OTUs, e o R² melhora em 20%. R² in-sample 0,26 → 0,37.

Os coeficientes dos MEMs de escala ampla não se transferem para o quadrante
excluído. O desenho em blocos é o teste mais duro para MEMs, porque extrapola
cada MEM no quadrante. Uma CV com folds aleatórios (interpolação) não foi
rodada.

A diferença entre k = 0 e S0 vem do número de fatores (2 contra 3), não do
espaço. Conclusão: nenhuma representação do espaço testada (fator latente
espacial, MEMs) melhora a predição de patches novos. As frações espaciais dos
MEMs (0,20 PA; 0,37 AB) são descritivas.

## 45. Cascata na escala latente: produto dos caminhos (2026-10-18)

Script `analysis/28_cascade_paths.R`.

Caminho *a* (*Didinium* → presa):
- brms hurdle negative binomial das contagens de cada presa, com
  *Didinium* + paisagem + seed + borda nas duas partes.
- Priors: b ~ N(0, 1); interceptos ~ t(3, 0, 2,5); shape ~ gama(2, 0,1).
- Expresso na escala da covariável do Hmsc (log1p padronizado), pela
  média sobre os patches das predições posteriores com *Didinium* = 0 e = 1.

Caminho *b* (presa → OTU): Betas das presas no Hmsc de dois níveis (c16,
todos os modos).

Efeitos:
- indireto = Σ a·b (o preditor linear é linear nas presas);
- total = direto + indireto;
- os draws dos dois estágios são pareados ao acaso (modular).

Diagnóstico:
- R-hat ≤ 1,004, ESS ≥ 2 160, 0 divergências.
- PPC: zeros observados 0,15 / 0,62 dentro dos ICs replicados; média e sd
  de log1p também.

| | média sobre OTUs (IC 95%) | fração do total | OTUs +/− (> 0,95) |
|---|---|---|---|
| a: *Didinium* → *Paramecium* | −0,99 SD (−1,29 a −0,69) | | |
| a: *Didinium* → *Colpidium* | +0,19 SD (−0,05 a 0,44) | | |
| direto | 0,097 (0,012–0,185) | 0,75 | 29 / 0 |
| indireto via *Paramecium* | 0,022 (−0,021–0,064) | 0,17 | 30 / 9 |
| indireto via *Colpidium* | 0,011 (−0,003–0,030) | 0,08 | 0 / 0 |
| indireto | 0,032 (−0,013–0,081) | 0,25 | 34 / 6 |
| total | 0,130 (0,041–0,216) | 1 | 71 / 2 |

- O efeito de *Didinium* sobre *Paramecium* vem sobretudo da parte hurdle
  (ausência; hu_didinium = +2,7).
- O total pelos caminhos coincide com o coeficiente do modelo sem presas
  (r = 0,96; medianas 0,131 e 0,135). A não-colapsabilidade distorceu pouco
  o teste da seção 36.

Leitura: há uma cascata fraca *Didinium* → *Paramecium* → bactérias
(indireta positiva porque *Paramecium* tem efeito negativo). Ela é ~1/4 do
total, mas o IC da média na comunidade inclui 0.

## 46. CV com folds aleatórios (interpolação) e relatório reestruturado (2026-10-18)

Mesmos modelos da seção 44. 4 folds sorteados dentro de cada paisagem
(analysis/12 `random`, saídas `*_cvr4*`; comparação analysis/18
`--cv=cvr4`).

| modelo (PA) | Δelpd vs sem espaço, 2 fatores (SE) | AUC CV mediana |
|---|---|---|
| sem espaço, 2 fatores | 0 | 0,64 |
| MEMs | −3 486 (266) | 0,63 |
| S0, 3 fatores, sem espaço | +1 122 (186) | 0,63 |
| dois níveis, fator espacial suave | +1 276 (190) | 0,68 |

Comparação direta dois níveis vs S0:

| folds | Δelpd (SE) | AUC: % OTUs melhor |
|---|---|---|
| aleatórios | +154 (89) | 93% |
| quadrantes | −8 (74) | 79% |

AB: MEMs pioram de novo. R² CV mediano 0,019 contra 0,028; o RMSE melhora
em só 13% das OTUs.

Leitura: a estrutura espacial é local. O fator espacial suave ajuda a
predizer patches vizinhos (interpolação), mas não uma área não amostrada.
Os MEMs como efeitos fixos sobreajustam nos dois esquemas. Isso muda o
item 5 do summary: de "espaço não ajuda a predizer" para "estrutura
espacial local".

Relatório reestruturado para ecólogos:
- corpo: Summary, dados, o que estrutura as comunidades, espaço e
  distúrbio, táxons, limitações, perguntas aos coautores;
- apêndice técnico A1–A9: modos, ajuste, variantes, cascata, MSR,
  partição por patch (inconclusiva), MEMs, filos;
- paleta Okabe-Ito.

Regra de parada combinada: não expandir mais o Hmsc. A sensibilidade a k
foi cancelada.

## 47. Pasta "Japan 2013" e legado do inóculo bacteriano (2026-10-19)

- A Kayoko enviou a pasta "Japan 2013" (agora em `data/raw/japan2013`). As notas do experimento dizem:
  - placas de reposição ficavam sob pouca luz, sem troca de meio, até entrar na paisagem;
  - as bactérias vieram das culturas-mãe de *Paramecium* e *Colpidium*;
  - o 16S foi de biofilme raspado (confirmar se vale para a rodada de 2015);
  - as paisagens começaram em dias diferentes.
- **Teste do legado do inóculo** (`analysis/29_dbrda_inoculum.R`): db-RDA agrupado com o ciliado inoculado como fator.
  - Na semana 6, a inoculação quase não prediz as presas presentes.
  - O ciliado inoculado afeta a composição em Hellinger (p = 0.001), mas não em rCLR (p = 0.78).
  - O efeito de *Paramecium* fica inalterado (p = 0.001 Hellinger; 0.011 rCLR).
- **Não testado:** associações por OTU no Hmsc (especialmente *Colpidium*). Refit só se a resposta sobre o inóculo dos patches "none" justificar.

## 48. Reprocessamento dos FASTQ brutos com DADA2 (planejado em 2026-10-21)

**Por quê.** A pasta da Silke tem os FASTQ brutos da rodada completa (AHWAP, 352 amostras), mas não tem as sequências representativas das OTUs nem os logs do pipeline. Sem sequências e sem um pipeline documentado, um revisor pode questionar a tabela de OTUs. Refazer isso no meio da revisão seria caro e arriscado, então a análise passa a ser consolidada sobre uma tabela que nós mesmos geramos e documentamos. Pela regra de parada, isso muda o Methods e pode mudar números do Abstract.

**Dados.**
- 352 pares R1/R2 (MiSeq 2 × 300), primers 341F/805R (V3–V4, amplicon de ~465 pb com primers).
- Destino: `data/raw/miseq_2015_AHWAP/` (somente leitura, fora do git), junto com `checksums.md5`, `report.html` e `Silketp.files`.
- Conferir os md5 antes de qualquer processamento.
- O piloto de 2014 (corrida A7Y52) fica fora.

**Ferramentas a instalar.** dada2, ShortRead, Biostrings e DECIPHER (Bioconductor), cutadapt e a base SILVA 138.x formatada para o DADA2. Registrar as versões.

**Pipeline** (`analysis/30_dada2.R`, com logs e checkpoints em `.rds`):
1. Remover os primers com cutadapt, descartando os pares sem primer.
2. Inspecionar os perfis de qualidade e escolher `truncLen` que mantenha pelo menos 20 pb de sobreposição (R1 + R2 ≥ ~445 pb após remover os primers). Rodar `filterAndTrim` com `maxEE` (2, 2).
3. `learnErrors` por direção (uma única corrida) e `dada` com `pool = "pseudo"`.
4. `mergePairs`, tabela de sequências, filtro de comprimento (~400–430 pb) e `removeBimeraDenovo` com `method = "consensus"`.
5. Classificar com `assignTaxonomy` (SILVA 138.x) e `addSpecies`. Remover cloroplasto, mitocôndria, eucariotos e as ASVs sem classificação em reino.
6. Montar a tabela de rastreio de leituras por amostra em cada etapa (input → filtrado → denoised → merged → sem quimeras → procarioto).

**Validação contra a tabela de OTUs** (`analysis/31_asv_vs_otu.R`). Critérios definidos antes de olhar o resultado:
- profundidade por amostra: correlação ASV × OTU e as mesmas amostras abaixo de 2.000 leituras;
- composição: Procrustes (PROTEST) e Mantel entre as distâncias Hellinger das duas tabelas, dentro de cada paisagem e no conjunto. Concordância aceitável: r ≥ 0,8;
- abundância relativa por gênero e família: correlação por táxon, em especial o grupo *Legionella*-like (cerca de 30% das leituras na tabela de OTUs);
- correspondência ASV → OTU por classificação e, para o piloto, por identidade com as `centers.fasta` de 2014;
- resultados rápidos: repetir o db-RDA por paisagem e o agrupado (seed, *Paramecium*, espaço). Esses resultados devem manter o sinal.
- robustez ao método de agrupamento: agrupar as ASVs a 97% de identidade com o DECIPHER (`AlignSeqs`, `DistanceMatrix` e `TreeLine` com `cutoff = 0.03`, ou `Clusterize`). Repetir as comparações acima com três tabelas: ASVs, ASVs agrupadas a 97% e OTUs originais. O DADA2 tende a dividir uma mesma variante em várias ASVs (Nearing et al. 2018), e alguns revisores preferem OTUs. Se os padrões ecológicos se mantiverem nas três, o resultado não depende do método.

**Decisão.**
- Se a validação passar, as ASVs viram a matriz principal. Refazer só o que entra no manuscrito: curadoria e QC, db-RDA (com MSR e o inóculo), Hmsc principal (16 cadeias, grade "fine"), decomposição da cascata, as duas CVs (blocos e aleatória) e os modelos com MEMs, se continuarem no texto. Nada de diagnóstico novo: o que for só sobre o Hmsc continua no apêndice, com as configurações já decididas.
- Se não passar, investigar a diferença antes de qualquer refit e discutir com os coautores.

**Custos e cuidados.**
- DADA2 com 352 amostras leva algumas horas multithread. O refit do Hmsc leva cerca de uma noite. Conferir os núcleos livres antes (regra do projeto) e rodar destacado.
- Depósito: as leituras brutas devem ir para o ENA/SRA na submissão. Pedir anuência aos coautores (Silke em especial).
- Agradecer/citar o pipeline original (Sinclair et al. 2015) apenas como histórico, se mencionado.

## 49. DADA2: escolha dos parâmetros (2026-10-21)

- Os 704 FASTQ (352 amostras) estão completos, com md5 conferido contra o `checksums.md5` da corrida.
- **cutadapt:** manteve 99,4% dos pares. Seis amostras não têm leituras (0–16 pares) e já ficavam de fora pelo limite de 2.000 leituras.
- **Qualidade:** o R1 fica bom até ~255 ciclos. A qualidade média do R2 cai abaixo de 20 por volta do ciclo 195, e uma faixa Q2 começa em ~190.
- **Teste em 12 amostras:**
  - Com truncLen 280 nada sobrevive, porque as leituras após remover os primers têm ≤ 283/279 pb.
  - 260/190 com maxEE (2, 4) mantém ~51% dos pares.
  - Em 4 amostras, ~96% dos pares se uniram, com sobreposição mediana de 24–39 pb.
  - Os comprimentos das ASVs ficam em 402–429 pb, bimodais em ~402 e ~427.
  - Usar só o R1 manteria 60–73%, mas daria sequências de 240–260 pb, perdendo o V4. Fica como alternativa se a união dos pares falhar.
- **Escolha:** truncLen (260, 190), maxEE (2, 4), truncQ 2, minOverlap 12, comprimento 395–435 pb.
- **Rodada completa:** agendada para as 21h com 16 núcleos (`output/models/run_dada2_tonight.sh`).

## 50. DADA2: resultado da rodada completa (2026-10-21, 21:00–21:24)

- **Leituras:**
  - 18,5 milhões de pares na entrada.
  - Sobra 50% após o filtro de qualidade e 48% após a união dos pares.
  - Restam 8,1 milhões (44%) após remover as quimeras. As quimeras somam 9,8% das leituras, mas são 92% das sequências únicas (19.085 → 1.429 ASVs).
- **Amostras:**
  - 293 com ≥ 2.000 leituras.
  - As 290 que passavam na tabela de OTUs também passam, mais 3.
  - Onze amostras perderam todas as leituras no filtro. Já tinham 0–24 pares na entrada e também ficavam de fora na tabela de OTUs.
- **Profundidade ASV × OTU por amostra:** r = 0,997. As ASVs têm em mediana 1,26× as leituras das OTUs.
- **Comprimentos:** 402 pb (8.052 sequências únicas antes das quimeras) e 427 pb (6.556), o padrão bimodal esperado.
- **Taxonomia (SILVA 138.2):**
  - Todas as ASVs são Bacteria. Cloroplasto e mitocôndria somam 4% das leituras e serão removidos na curadoria.
  - Legionellaceae: 32 ASVs com 55% das leituras. Uma única ASV de *Legionella* (427 pb) tem 4,1 milhões de leituras, 51% do total.
- **Modelo de erros:** ajusta bem aos dados observados nas duas direções. No R2, as transições A→C e T→G têm erro alto em qualidade baixa, o que é típico desta corrida.
- **Próximo passo:** `analysis/31_asv_vs_otu.R`, a validação da seção 48, incluindo o agrupamento a 97% com o DECIPHER.

## 51. Validação ASV × OTU: resultado (2026-10-21, `analysis/31_asv_vs_otu.R`)

Todos os critérios da seção 48 passaram.

- **Composição** (Hellinger, 290 manchas rarefeitas a 2.000 leituras): Procrustes r = 0,96–0,99 e Mantel r = 0,99, todos com p = 0,001. Vale para ASV × OTU, ASV a 97% × OTU e ASV × ASV a 97%, no conjunto e em cada paisagem. O valor mais baixo é 0,964 (No_2).
- **Tamanho das tabelas:**
  - ASVs: 1.395 após a curadoria, 897 após a rarefação, riqueza mediana de 80 por mancha.
  - ASVs a 97%: 580, riqueza mediana de 60.
  - OTUs: 533, riqueza mediana de 156. A tabela original tem mais táxons raros por amostra, provavelmente ruído do agrupamento sem denoising. Isso muda medidas de riqueza, mas não a composição.
- **Legionellaceae:**
  - 54% das leituras nas ASVs e 51% nas OTUs (classificação RDP ou SILVA), com r = 0,998 entre amostras.
  - Uma única ASV tem 50% das leituras.
  - A classificação CREST/SILVA antiga deixava 40% das leituras "Unclassified". Essas leituras são as *Legionella* da classificação RDP. Isso explica as diferenças no nível de classe (Gammaproteobacteria 0,61 × 0,16), sem diferença de composição.
- **db-RDA com todas as paisagens juntas** (seed, *Didinium*, presas, borda | paisagem):
  - Hellinger: idêntico nas três tabelas. seed tem F 4,7–5,0 e *Paramecium* F 3,7–3,9 (p = 0,001); *Didinium*, *Colpidium* e borda não são significativos.
  - rCLR: ASV e OTU iguais (*Paramecium* p = 0,008/0,013, seed não significativo). Nas ASVs a 97%, seed (p = 0,017) e *Paramecium* (p = 0,003) ficam mais fortes.
- **Decisão (seção 48):** as ASVs podem virar a matriz principal. A refazer: curadoria e QC, db-RDA, Hmsc principal, cascata e validações cruzadas. Aguarda a confirmação do usuário antes do refit.

## 52. Refit com as ASVs e a variante filogenética (planejado em 2026-10-21)

- **Chave `PHASE1_DATA=asv`:** gera `data/derived/phase1_inputs_asv.rds` (292 manchas, 339 ASVs em presença/ausência, 150 em abundância). Os modelos ganham o sufixo `_asv`, e os resultados das OTUs ficam intactos.
- **Modelo principal:** Hmsc de dois níveis, grade "fine", nf 1 + 2, 16 cadeias, agendado para 00:00 de 22/10 (`output/models/run_c16_asv.sh`).
- **Em 22/10:** refazer com as ASVs o db-RDA (06, 22, 29), os modos (26, 11, 19), a cascata (28), as validações cruzadas (12, 18) e os MEMs (27).
- **Variante filogenética (22/10):**
  - Árvore das ASVs do modelo: alinhamento com o DECIPHER e máxima verossimilhança com o `phangorn`. Correlação filogenética como matriz C no Hmsc.
  - Configuração igual à do modelo principal.
  - Critério:
    - ρ claramente > 0: uma frase sobre sinal filogenético no Abstract;
    - a validação cruzada melhora para as ASVs raras: a filogenia passa para o modelo principal;
    - nenhum dos dois: apêndice.
  - A árvore de ~400 pb resolve mal as relações profundas; isso entra como limitação.

## 53. Refit com as ASVs: resultados da noite de 21–22/10

- **Modelo principal** (2 níveis, grade "fine", 16 cadeias; 292 manchas, 339 ASVs).
  - Os modos se repetem quase exatamente:
    - modo 1: 8 cadeias, α ≈ 1,28, parcela espacial do resíduo 0,42;
    - modo 2: 5 cadeias, α ≈ 0,51, parcela 0,29;
    - modo 3: 3 cadeias, α = 0,5, parcela 0,19.
    - Com as OTUs eram 0,41/0,28/0,19.
  - O modo 1 converge por completo: R-hat máximo 1,015 (Beta) e 1,022 (Omega). Os modos 2 e 3 têm sub-modos, como antes.
  - **Partição da variância:** igual nos três modos. Paisagem 0,17–0,18, seed 0,03, presas 0,05, *Didinium* 0,009, borda 0,012; total explicado ~0,27.
- **Mudança importante: o número de táxons com resposta clara a seed** (suporte > 0,95; contagens de cada modo):
  - **seed:** 44–51 das 339 ASVs positivas (13–15%), contra 196–233 das 466 OTUs (~45%).
  - ***Didinium*:** 1–2 ASVs, contra 16–42 OTUs (perto do acaso). Agora o efeito é claramente nulo.
  - ***Colpidium*:** + 34–53. ***Paramecium*:** − 24–32. Borda: + 13–32. A direção e a ordem de grandeza são as mesmas das OTUs.
  - **A profundidade não explica a diferença:** ela não difere entre seed e sem seed (log, p = 0,14 nas OTUs e 0,27 nas ASVs). A riqueza acompanha a profundidade nas duas tabelas (r = 0,61 e 0,71).
  - **Interpretação provável:** a tabela de OTUs tinha muitas OTUs de prevalência intermediária (prevalência média 0,47 contra 0,30) que são variantes ou ruído de poucos táxons reais. Elas compartilham a resposta desses táxons e multiplicam a contagem. O efeito de seed sobre a composição continua forte (db-RDA, seção 51) e a fração explicada é parecida. Muda a frase "metade das OTUs".
- **Validação cruzada** (ASVs; seção 46 para as OTUs):
  - **MEMs pioram a previsão:** Δelpd −8.710 (EP 418) por quadrante e −2.493 (EP 207) com dobras aleatórias.
  - **Fator espacial suave contra S0:** Δelpd −73 (EP 55) por quadrante; +142 (EP 52) com dobras aleatórias, com AUC 0,64 contra 0,60 e 91% das ASVs melhorando.
  - **Abundância:** R² da validação aleatória 0,018 sem espaço e 0,012 com MEMs.
  - A conclusão "estrutura espacial local" se mantém e fica mais nítida.

## 54. ASVs, passo 1: composição, inóculo e cascata (2026-10-22)

- **db-RDA por paisagem** (`dbrda_*_d2000_asv`): mesmo padrão das OTUs.
  - Espaço sem distúrbio: Hellinger 0,10–0,11; rCLR 0,32 em No_2.
  - Recurso: pequeno e significativo.
  - High_3: recurso 0,10/0,21 e presas 0,05/0,14.
  - Nenhum fragmento muda de significância de forma relevante.
- **MSR:** a fração única do ambiente após a correção é um pouco maior que nas OTUs (0,007–0,059). High_2 passa a significativo (p = 0,025; era 0,07).
- **Inóculo:** idêntico. O ciliado inoculado afeta a composição em Hellinger (p = 0,001), mas não em rCLR. *Paramecium* continua significativo com o inóculo no modelo.
- **Cascata** (produto de caminhos; modelos de presas sem mudança: *Didinium* → *Paramecium* a = −1,00, IC −1,28 a −0,70; R-hat ≤ 1,004, sem divergências).

  | Efeito | ASVs (média sobre os táxons, IC 95%) | OTUs |
  |---|---|---|
  | Direto | 0,013 (−0,065 a 0,096); 2 ASVs com suporte | 0,097 (0,011 a 0,185); 29 OTUs |
  | Indireto | 0,028 (−0,014 a 0,071); 69% do total | 0,032 (−0,013 a 0,081); 25% |
  | Total | 0,041 (−0,032 a 0,118) | 0,130 (0,041 a 0,216) |

  - Concordância com o modelo sem presas: r = 0,95.
  - **Consequência para o texto:** o "pequeno efeito positivo total de *Didinium*" sobre as bactérias não se sustenta com as ASVs. O que resta é o efeito sobre *Paramecium* e um caminho indireto via *Paramecium*, não distinguível de zero. O efeito direto nas OTUs vinha provavelmente da mesma multiplicação de OTUs ruidosas vista em seed (seção 53).

## 55. BLAST das ASVs principais (2026-10-22)

- **Consulta:** as 32 Legionellaceae e as 10 ASVs mais abundantes (40 sequências; `output/phase1/dada2/blast_query.fasta`).
- **Busca 1, BLAST online na NCBI** (`core_nt`, RID DKZ54RV1016; saída em `output/phase1/dada2/blast_core_nt_DKZ54RV1016.txt`).
  - **ASV0001** (51% das leituras): 99,8% sobre 427 pb com o clone KF945130, da água de cultivo de reprodutores de peixe (estudo não publicado).
  - **Mesma ASV contra as linhagens associadas a amebas:** 100% sobre 388 pb com *Legionella* sp. LLAB_8 e LLAB_41 (MG591768, MG591758), de *Arcella hemisphaerica*. Fonte: Gomaa, Gersh & Cavanaugh 2018, *J. Eukaryot. Microbiol.* 65: 661–668, doi:10.1111/jeu.12511, conferido no PubMed (PMID 29443446).
  - **Parentes seguintes:** *Legionella* não cultivadas de água potável, 97–98% (Wullings et al. 2011, *Appl. Environ. Microbiol.* 77: 634–641, PMID 21097586).
  - **ASV0010, 0011 e 0013:** diferem de ASV0001 em 1–2 bases.
- **Busca 2, RefSeq 16S local** (BLAST+ 2.17 e `bacteria.16SrRNA.fna` da NCBI; saída em `blast_16S_refseq_local.tsv`).
  - A espécie descrita mais próxima da ASV0001 é *Legionella drozanskii* LLAP1, com apenas 94,6% de identidade.
  - As demais Legionellaceae ficam entre 88% e 94,6% de identidade com espécies descritas.
  - Interpretação: uma linhagem não descrita de bactéria parecida com *Legionella* associada a amebas, provavelmente um gênero ou espécie novos. Limiares de identidade para delimitar táxons: [CITAR: limiares de identidade de 16S para espécie e gênero].
  - As outras ASVs abundantes têm 99–100% de identidade com espécies descritas: *Paracoccus yeei*, *Runella defluvii*, *Prosthecobacter dejongeii*, *Pseudomonas oryzihabitans*, *Reyranella aquatilis*, *Devosia insulae*, *Ancylobacter polymorphus* e *Azospirillum oryzae*.
- **Contratempos:**
  - A busca em linhagens-tipo no BLAST online ficou na fila por mais de uma hora, por isso foi refeita localmente.
  - A base pré-formatada `16S_ribosomal_RNA` deu erro de LMDB no macOS. Foi refeita com `makeblastdb -blastdb_version 4`.

## 56. Depósitos: ENA e Zenodo (planejado em 2026-10-22)

- **ENA:** o fluxo está em `docs/ena_submission.md`, com `analysis/34_ena_prepare.R` (planilha de amostras ERC000025, manifestos e MD5) e `analysis/35_ena_submit.sh` (Webin-CLI). O usuário faz o depósito depois da autorização dos coautores.
- **Reprodução a partir do ENA:** `analysis/30_dada2.R fetch <PRJEB>` baixa os arquivos submetidos e confere o MD5. `DADA2_RAW` aponta o pipeline para essa pasta.
- **Zenodo:** antes da submissão, formatar o `.qmd` (relatório e compêndio) para depósito, mostrando o fluxo completo das análises, dos FASTQ às figuras: ordem dos scripts, versões e o caminho a partir do ENA. Decidir com os coautores o que entra, já que os dados de protistas e o desenho são de outros autores.

## 57. Sinal filogenético nas respostas (2026-10-22)

- O Hmsc com matriz de correlação filogenética (C) foi cancelado: ~19 s por
  iteração, ~6 dias por cadeia (145 h para 27.500 iterações).
- Substituto post hoc (`analysis/38_phylo_signal_betas.R`): Pagel's λ (phytools,
  LRT contra λ = 0) das médias posteriores dos betas do modo 1 (339 ASVs),
  árvore ML ultramétrica e árvore taxonômica. Só λ, sem Blomberg's K
  (decisão do Diogo: um índice só; Münkemüller et al. 2012).
- Versão com SD posterior como erro de medida descartada: λ = 1 com p = 1 em
  todos os termos (var das médias ≈ SD² médio; médias já encolhidas).
- Resultado (ML / taxonomia): seed 0.71 / 0.80; Colpidium 0.48 / 0.60;
  Paramecium 0.45 / 0.35 (todos p < 0.001); Didinium 0.19 (p = 0.045) /
  0.10 (p = 0.09); edge 0.03 / 0.00 (n.s.).
- Entrou no Abstract, Methods e Results do manuscrito (com Pearse et al. 2025
  GEB e Revell 2012) e no relatório (item 7 do sumário e seção própria).

## 58. Benchmark do Hmsc-HPC para a variante filogenética (2026-10-22)

- Ambiente: ~/.venvs/hmsc-hpc (Python 3.12 via Homebrew, TensorFlow 2.21 CPU,
  tensorflow-probability 0.25, hmsc-hpc do GitHub sem a dependência CUDA) e
  Hmsc-R 3.4-1 (GitHub) numa biblioteca separada (~/.venvs/hmsc-hpc/Rlib);
  as análises principais continuam no Hmsc 3.3.7 do CRAN.
- Script: analysis/41_hmsc_hpc_benchmark.R (modelo principal fine nf 1+2,
  ASVs; 1 cadeia; 500 iterações; float64; CPU).
- Resultado (s/iteração): sem filogenia 0.005; com a matriz C 0.84; com a
  árvore ML e phyloFast 0.038 (≈ 17 min por cadeia de 27.500 iterações).
  O Hmsc em R levava 0.05 sem filogenia e ~19 com C. phyloFast é exato
  (mesma posterior que a versão com C; documentação do Hmsc 3.4-1).
- Ressalva: uma cadeia por vez; outro processo (fp_occu, ~4 núcleos) rodava
  em paralelo durante parte da medida.

## 59. Resultados da madrugada de 2026-10-23: gllvm e Hmsc filogenético

**gllvm NB (analysis/40, 10 starts, 98 min):** os 10 starts chegaram ao mesmo
logLik (−157 922.8) do teste com 1 start, mas o aviso de variâncias negativas
(300 cargas latentes) persiste, então os erros-padrão de Wald e as contagens
de ASVs com efeito não são confiáveis. Os coeficientes concordam com o Hmsc
(Spearman 0.54–0.72; mesmo sinal em 68–77% das ASVs). Uso: checagem de
direção dos efeitos, não de contagens.

**Hmsc filogenético com Hmsc-HPC (analysis/42; 16 cadeias; 1 h 51 min):**
- ρ = 0.71 (95%: 0.63–0.78) no modo 1; igual entre cadeias e modos.
- Os três modos persistem (fração espacial do resíduo 0.40 / 0.32 / 0.20;
  10 / 4 / 2 cadeias), como no modelo principal (0.42 / 0.29 / 0.19).
- Modo 1: R-hat máx. 1.007, ESS mín. 1187 (betas).
- Coeficientes vs. modelo principal (modo 1): Spearman 0.83–0.95.
- ASVs com suporte > 0.95 (filo vs. principal, +/−): seed 59/8 vs 51/3;
  Didinium 3/1 vs 1/0; Paramecium 10/39 vs 5/32; Colpidium 56/11 vs 34/9;
  edge 44/0 vs 13/0. A filogenia aumenta o número de efeitos claros; o
  Didinium continua abaixo do acaso.

## 60. O modelo filogenético passa a ser o principal (2026-10-23)

- Decisão do Diogo: o modelo de ocorrência com a filogenia (analysis/42) é o
  principal; o modelo sem filogenia vai para o suplemento (S7), junto com o
  λ de Pagel por preditor (S8).
- analysis/43 importa as amostras do Hmsc-HPC num objeto do Hmsc 3.3.7 com a
  matriz C (mesma posterior do phyloFast; conferido amostra a amostra contra a
  importação do 3.4-1) e grava a posterior de ρ.
- Re-rodados no modelo filogenético: 26 (modos), 10, 11 e 19 por modo, 28
  (cascata; as saídas sem filogenia ficaram com o sufixo _nophylo) e 36
  (figuras na árvore; versões _nophylo guardadas).
- ρ = 0.72 (0.64–0.79), sem massa em zero, igual nos três modos.
- Modo 1 (10 cadeias): betas convergidos (R-hat máx. 1.01). Modos 2 e 3: os
  fatores latentes não convergem; no modo 3 (2 cadeias) 10% dos betas têm
  R-hat > 1.1.
- Números que mudaram: fração explicada pelos preditores 0.30 (antes ~0.25);
  seed +59–60 ASVs; Colpidium +56–68; Paramecium −33–39; edge +44–67;
  Didinium 3–6 (abaixo do acaso, ~17). Cascata: efeito total 0.036
  (−0.038 a 0.111), indireto positivo em 36 ASVs (antes 28).
- A validação cruzada e os modelos com MEMs continuam sem filogenia (dito
  nos Methods).

## 61. Profundidade de sequenciamento como covariável (2026-10-23)

- A presença/ausência vem das contagens não rarefeitas (≥ 2.000 leituras) e
  a profundidade varia 300× entre patches (2.027–655.050; mediana ~20 mil).
  Ela prevê a riqueza observada das ASVs modeladas (r = 0.71), mas quase não
  se relaciona com os preditores (R² = 0.045; seed 0.000; Colpidium +0.04
  log10 por DP, p = 0.065; No_3 +0.12, p = 0.04).
- Risco: parte do efeito positivo do Colpidium pode ser detecção.
- Variante: modelo filogenético principal + log(profundidade) como covariável
  (R/hmsc_model.R depth = TRUE; analysis/42 e 43 com "depth"; 28 com
  "depth"). Rodada no Hmsc-HPC lançada em 2026-10-23 10:32
  (output/models/run_hmsc_hpc_phylo_depth.sh).
- Decisão depois dos resultados: se os efeitos dos preditores mudarem pouco,
  manter o modelo atual como principal e reportar a variante no suplemento;
  se o Colpidium mudar, adotar a variante com profundidade como principal.

**Resultado (2026-10-23, 12:50; 2 h 18 min no Hmsc-HPC):** log(profundidade)
aumenta a detecção de 335 de 339 ASVs e explica 0.19 da variação. O
Colpidium passa de 56–68 ASVs positivas / 6–11 negativas para 34–44 / 22–25
(associação mista); Paramecium 13–17 / 29–36; seed 61–62 / 9–12; edge 34–52;
Didinium 1 / 3–6. ρ = 0.73 (0.65–0.79). Modos: 9 / 1 / 6 cadeias (modo 1
convergido, R-hat máx. dos betas 1.02). Cascata: total 0.003 (−0.050 a
0.055), indireto positivo em 32 ASVs. **Decisão (regra acima): o modelo com
filogenia e profundidade é o principal**; os sem profundidade (_nodepth) e
sem filogenia nem profundidade (_nophylo) vão para o suplemento (S7, Tabelas
S9–S10). Manuscrito, suplemento e relatório recompilados.

## 62. Fora do manuscrito: a comparação com a tabela de OTUs (2026-10-23)

- Decisão do Diogo: a validação ASV × tabela de OTUs da Uppsala sai do
  manuscrito e do suplemento (só faz sentido para quem acompanhou a obtenção
  dos dados). Fica no relatório (apêndice A7), neste plano (seções 50–51) e no
  compêndio do Zenodo.
- No lugar: S2 "Robustness to sequence clustering" (ASV × ASV a 97% com
  DECIPHER; Procrustes 0.96–0.99, Mantel 0.99; db-RDA conjunta: Paramecium
  significativo nas duas tabelas e transformações, seed com Hellinger nas
  duas e com CLR robusto só nas ASVs agrupadas). Os Methods ficaram com uma
  frase; os parâmetros do DADA2 estão no S1.

## 63. Rota bactéria → ciliado: as bactérias explicam parte do resíduo dos ciliados? (2026-11-16)

- Origem: e-mail da Catalina (16/11/2026). Ela propõe a pergunta inversa à
  dos modelos de ocorrência: a composição bacteriana explica parte da
  distribuição de *Paramecium* e *Colpidium* que os preditores do JAE 2017
  deixaram sem explicação? Com as duas direções, a história fica top-down
  (*Didinium* → ciliados → bactérias) + bottom-up (bactérias → ciliados).
- Regra de parada: passa. Se a Introdução usar o enquadramento top-down +
  bottom-up, um revisor vai pedir esse teste, e o resultado pode mudar uma
  frase do abstract.
- Limite declarado de saída: bactérias e ciliados foram amostrados juntos
  (semana 6), então a associação é simétrica e a direção não é identificável.
  Pesam ainda o legado do inóculo (os ciliados vieram com as bactérias das
  culturas-estoque) e o DNA de bactérias dentro dos ciliados (simbiontes,
  vacúolos; possivelmente a linhagem *Legionella*-like). O resultado é
  **associação preditiva**, não efeito bottom-up causal. Lado top-down tem
  base experimental (*Didinium* e semente manipulados); o bottom-up não.
- Script: `analysis/47_bacteria_to_ciliates.R` (`brms`, cmdstanr).
  - Resposta: contagem de cada ciliado na semana 6, hurdle negative binomial
    (mesmos preditores na parte de zeros e na de contagem).
  - Linha de base: paisagem, seed, *Didinium*, borda, ciliado inoculado e o
    outro ciliado (log1p, padronizado).
  - Composição bacteriana: 5 primeiros eixos de PCA das contagens
    rarefeitas transformadas por Hellinger (1.405 ASVs; eixos 1–5 = 30, 14,
    8, 6 e 4% da variação).
  - Sensibilidades: 10 eixos; eixos sem Legionellaceae; com a contagem da
    semana 5 do mesmo ciliado (as bactérias explicam algo além da população
    que já estava lá?).
  - Comparação: CV espacial em blocos de 4 folds (quadrantes 5 × 5, os mesmos
    do Hmsc), diferença de elpd para a linha de base; Bayes R² e fração do
    resíduo da linha de base capturada, (R²_full − R²_base) / (1 − R²_base).
  - Regra de decisão (fixada antes de rodar): as bactérias explicam parte do
    resíduo só se elpd_diff(bact5 − base) > 2 EP e o sinal se mantém sem
    Legionellaceae.
  - Priors: b ~ N(0, 1) na contagem e N(0, 1,5) na parte de zeros;
    interceptos student_t(3, 0, 2,5) e logistic(0, 1); shape ~ exponential(1).
  - Diagnósticos: R-hat, ESS, divergências, PPC (proporção de zeros,
    densidade de log1p) e I de Moran dos resíduos por paisagem.
  - Teste rápido (16/11, 1 cadeia, 300 iterações): roda sem erro;
    *Colpidium* tem 62% de zeros e *Paramecium* 15%.
- Rodada: 12 ajustes + 48 reajustes da CV, estimativa de 30–60 min com 4
  núcleos. Agendada para 17/11, com a máquina livre:
  `PHASE1_DATA=asv nohup Rscript analysis/47_bacteria_to_ciliates.R 4 > output/models/47_b2c.log 2>&1 & disown`
  (conferir PPID = 1; esperar a linha `DONE analysis/47` no log).
- Saídas: `output/phase1/extras_asv/b2c_*.csv`,
  `output/figures/ppc_b2c_*.png`, `output/models/b2c_*.rds`.
- Agendado em 16/11 22:41 via `output/models/run_b2c_noon.sh` (nohup, PPID 1):
  espera até 17/11 12:00, adia em passos de 10 min se a carga > 10, roda com
  `caffeinate -i`; log em `output/models/47_b2c.log`.
- 17–18/11: o agendador morreu com uma reinicialização; relançado, disparou às
  09:44 de 18/11 e morreu em segundos. Causa: `caffeinate -i Rscript` em
  segundo plano mata o processo (sem caffeinate roda normalmente; teste em
  18/11). Rodada refeita em 18/11 14:4x sem caffeinate.

**Resultado (2026-11-18, 22 min):** convergência limpa (0 divergências,
R-hat 1.00, ESS ≥ 2.749); PPCs adequados; Moran residual em 6 de 16 testes.
Não sustentado pela regra: Paramecium ΔELPD(bact5 − base) = 2.6 ± 5.1 (sem
Legionellaceae 1.3 ± 4.6; com contagem da semana 5 −2.2 ± 4.6); Colpidium
−13.1 ± 4.9 (piora, sobreajuste); 10 eixos pior nos dois. Ganho só dentro da
amostra (12% e 7% do resíduo). Única associação clara: eixo B1
(Legionella-like + / Pseudomonas, Prosthecobacter −) com a abundância de
Paramecium, 0.31 (0.12–0.51), a mesma covariação do db-RDA. Relatório:
`analysis/47_b2c_report.qmd` → PDF em
`output/sharing/2026-11-18_catalina/bacteria_to_ciliates_test.pdf`.

## 64. H2: o predador transborda para as manchas vizinhas? (2026-12-19)

**Por quê.** A Introdução da Catalina (rascunho de 16/12) tem a H2: manchas sem predador vizinhas de manchas com *Didinium* diferem das mais distantes. A H2 não tinha método. Pela regra de parada, o teste passa por pouco: só mudaria o abstract se desse positivo, mas um revisor pediria o teste se a H2 ficar na Introdução.

**Desenho (`analysis/48_h2_spillover.R`).**
- Unidade: manchas sem *Didinium* estabelecido na semana 6.
- Exposição: número de vizinhas rook com *Didinium* na semana 6; sensibilidade com vizinhas-semana das semanas 3 a 6, contadas nas 400 manchas e sem toro.
- Bactérias: db-RDA agrupado (Hellinger e rCLR), termo marginal, permutações dentro das paisagens; variantes com 5 MEMs por paisagem e sem presas.
- Rota pelas presas: hurdle NB das contagens de *Paramecium* e *Colpidium* na semana 6, com os priors e a linha de base da §63, em todas as manchas sem *Didinium* das quatro paisagens.
- Regra fixada antes: P < 0.05 nas duas transformações e mantido com MEMs; para as presas, intervalo de 95% sem o zero.

**Resultado (19/12): não sustentada.**
- 228 manchas sequenciadas sem *Didinium*: 107, 73, 37 e 11 com 0, 1, 2 e 3 vizinhas com *Didinium*.
- Termo de vizinhança no db-RDA: Hellinger P = 0.28–0.42; rCLR P = 0.19–0.51, em todas as variantes.
- Presas (315 manchas): os modelos convergiram (R-hat ≤ 1.002, ESS ≥ 2.041, 0 divergências).
  - *Paramecium*: contagem 0.00 (−0.13 a 0.13), zeros −0.03 (−0.64 a 0.54).
  - *Colpidium*: contagem 0.03 (−0.37 a 0.44), zeros −0.21 (−0.49 a 0.08).
- Interpretação: o *Didinium* já não alterava a composição na própria mancha; a vizinhança também não muda as presas, então não há rota para um transbordamento.

## 65. Depósitos: ENA e Zenodo em andamento (2026-12-20)

- Java 21 (Temurin) instalado; Webin-CLI 11.0.0 em `tools/webin-cli.jar` (fora do git). Coordenadas do NIES no `34` (36.0501, 140.1195; pin do Google Maps indicado pelo usuário).
- Rascunhos no Gmail pessoal, não enviados: à Silke, pedindo autorização por escrito para o depósito no ENA; à Kayoko, pedindo a data da coleta da semana 6 e o acordo sobre depositar os dados de protistas no Zenodo.
- `analysis/49_zenodo_deposit.R` (zen4R): cria ou retoma um rascunho no Zenodo, reserva o DOI e envia o pacote do `46` mais o tarball de um tag do GitHub (baixado com `gh`, funciona com o repositório privado). Nunca publica; testar primeiro no sandbox.
- Pendências: termo ENVO do meio ambiental; data da semana 6; ORCIDs; afiliação da Omneya (a Silke passou um e-mail do IVL); licença; refazer o pacote do `46`; criar o tag.
- Atualização (2026-12-20): ORCIDs de sete autores informados pelo DBP (dígitos verificadores conferidos; Kawachi e Takamura sem ORCID) e licença CC BY 4.0 para os dados; ambos já no `49` e em `docs/zenodo/README.md`. Seguem pendentes: ENVO do meio, data da semana 6, afiliação da Omneya, ordem dos autores do meio, rebuild do `46`, tag.
- Release v1.0 publicada em 2026-12-20 (commit 2cb8996, tag v1.0) com a integração GitHub–Zenodo: código sob MIT, DOI da versão 10.5281/zenodo.25451656, DOI conceito (todas as versões) 10.5281/zenodo.25451655, https://zenodo.org/records/25451656. Antes do tag, `CLAUDE.md`, `manuscript/phase1_draft.qmd` e `manuscript/discussion_outline.md` saíram do git (mantidos localmente, gitignored) e os e-mails de coautores saíram do plano; o histórico do git ainda os contém. Pendente: o pacote de dados (`46` + `49`) depende da Silke e da Kayoko; o `49` deve passar a apontar para o DOI do código em vez de subir o tarball, e o `46` ainda copia o rascunho do manuscrito.
- ENA: estudo registrado pelo DBP em 2026-12-20, PRJEB132693 (submissão ERA37907297), privado até a data de liberação escolhida no portal. Manifestos refeitos com `34` (352). Acesso já no `49`, no README do Zenodo e no Data availability do docx. Próximo: planilha de amostras ERC000025 (depende da data da semana 6 e dos termos ENVO) e, com a autorização da Silke, o envio das leituras pelo `35`.
- ENVO (2026-12-20, conferidos no OLS4): laboratory environment [ENVO:01001405], microcosm [ENVO:01000621] e, para o meio, fresh water [ENVO:00002011], porque o ENVO não tem classe de material para meio de cultura (só termos de cultura de células) e o protozoan pellet medium é um meio de água doce. Planilha de amostras refeita; só a data da coleta (2013-07) aguarda a Kayoko.
- ENA amostras (2026-12-20): 352 registradas pelo DBP (ERS33278291 em diante, SAMEA…, PRIVATE), acessos em `data/derived/ena/ena_sample_accessions.csv` (aliases = manifestos). `35` agora usa Webin-77864 por padrão, passa a senha por `-passwordEnv` e retoma pulando amostras já OK. Envio das reads (7,4 GB) aguarda resposta da Silke ao pedido enviado hoje às 13:04 UTC.
- Validação Webin-CLI (2026-12-20): 346 OK; 6 amostras com FASTQ vazio (20 bytes, 0 reads: H3-3-5, H3-3-7, H3-3-9, H3-3-10, H3-4-2, H3-4-3) não têm o que depositar. O `34` agora não gera manifesto para elas e as lista em `data/derived/ena/no_reads.tsv`; ficam registradas só como amostras. Bug do `35` (atribuição com $( ) falhando sob set -e encerrava o script em silêncio) corrigido.
- Envio das reads bloqueado (2026-12-20): Webin-CLI valida com a conta Webin-77864 (API aceita a senha), mas o FTP webin2.ebi.ac.uk recusa o login (530), também via curl e também depois de trocar a senha para só letras e números. Problema do lado do ENA (conta nova?); mensagem ao helpdesk redigida para o DBP enviar pelo formulário. `35` agora para no primeiro erro de login.
- Periódico-alvo (2026-12-20): **Molecular Ecology** (decisão do DBP; FEMS Microbiol Ecol descartada por ser nicho). Docx da Catalina formatado em tracked changes segundo as normas (PDF das author guidelines nos Downloads do DBP): título com as palavras-chave nos primeiros 65 caracteres, running title, abstract com 248 palavras, 6 keywords, "Materials and Methods", Conclusion virou o último parágrafo da Discussion, cabeçalhos vazios removidos, seções Data Accessibility and Benefit-Sharing, Author Contributions (rascunho a confirmar) e Conflict of Interest depois das referências; financiamento pendente nos Acknowledgements. Abstract a Discussion: cerca de 7.200 palavras sem legendas (limite 8.000). Introdução: 39 citações verificadas no OpenAlex/Crossref e adicionadas à lista; ficaram como [CITAR] Ye et al. 2023 e Holyoak 2008 (não encontrados; candidato Holyoak 2000); o placeholder "X and Y (REF)" foi preenchido com Pace et al. 1999 e Shurin et al. 2002. Corrigido nos Methods da H2: vizinhos contados nas 100 manchas de cada paisagem (estava "400").

## 66. Reporte segundo Davis & Kay, Zuur & Ieno e BARG (2026-12-20)

- Pedido do DBP: conferir se a Data analysis segue Davis & Kay (2023), Zuur & Ieno (2016) e o BARG (Kruschke 2021). Davis & Kay (Box 2) e a tabela do BARG lidos via Scholar Gateway (o BARG reproduzido em artigos da Wiley; o original da Nature e o Zuur & Ieno não estão no acervo). Oito lacunas, quase todas no Hmsc: priors default não listadas, ESS não reportado, sem checagem preditiva, sem sensibilidade às priors, sem exploração dos preditores, sem checagem dos resíduos, unidade de inferência e tamanhos amostrais fora da Data analysis, versões do Hmsc-HPC.
- Decisão: sem sensibilidade às priors do Hmsc (refit de ~2 h, posterior já multimodal; DBP concordou em só justificar as priors). O priorsense não se aplica ao Hmsc (amostrador de Gibbs, sem log prior, priors em grade discreta); usado nos modelos brms.
- `analysis/50_model_checks.R` (sem reajustar o Hmsc; ~2 min): colinearidade (máx. |r| 0,46 *Didinium* × *Paramecium*; VIF ≤ 1,46); checagem preditiva nos modos 1 e 3 (prevalência de todas as 339 ASVs dentro do IP 95%; riqueza 95% das manchas; DP da riqueza 38,5 obs. × 37,4 rep., p = 0,01); resíduos de riqueza sem relação com os preditores (|r| ≤ 0,01), e só fracamente parecidos entre vizinhas (Moran's I 0,17–0,27 em 3 das 4 paisagens; o DBP corrigiu: I ≈ 0,2 não é "autocorrelação espacial" no sentido forte, o texto diz "weakly similar between neighbouring patches"); efeitos fixos concordam com o modelo com MEMs (Spearman 0,79–0,91; mesmo sinal em 100% das ASVs apoiadas, 93% para seed); priorsense: LCBD sem alertas; modelos hurdle com possíveis conflitos, sobretudo na parte zero; com priors 2,5× mais largas o caminho *a* de *Paramecium* vai de −1,00 (−1,28 a −0,71) a −1,09 (−1,37 a −0,79) e a H2 não muda. Modelos da H3 não reajustados (conclusão vem da CV).
- Texto: Data analysis (unidade de inferência, exploração, priors e justificativa, checagens), Results (ESS, PPC, resíduos, priors largas) e suplemento S10 (tabelas) no docx da Catalina em tracked changes; corpo do Abstract à Discussion com 7.888 palavras. SI ganhou sumário.

## 67. Data da semana 6 e placas de reposição (2026-12-22)

- **Data da coleta (K. Fukumori):** início do experimento em 24/06/2013 (semana 0) e fim em 08/08; a semana 6 corresponde a 5–8 de agosto de 2013. A data foi contada pelo cronograma, não lida de um registro da coleta. O `34` passa a usar `2013-08-05/2013-08-08`.
- **Pendente no ENA:** as 352 amostras registradas em 20/12 têm `2013-07`, que está errado. Rodar o `34` de novo e atualizar as amostras no portal Webin.
- **Zenodo:** K. Fukumori concorda com o depósito dos dados, incluindo os de protistas.
- **Placas de reposição:** já continham bactérias ao entrar na paisagem, pelo que K. Fukumori lembra. Em 24/12, K. Fukumori precisou (de memória): eram preparadas com meio esterilizado (0,55 g/L de pellet em água deionizada), como no artigo de 2017, provavelmente sem meio das culturas-mãe; as bactérias devem ter vindo dos pellets, das sementes ou do ar. O distúrbio provavelmente trocou a comunidade bacteriana por outra, de origem diferente. Confirmar com o George, se possível.
- **Origem das bactérias (K. Fukumori, 2026-12-23, a partir de `Experiment_notes_Japan.xlsx`):**
  - o meio levava pellet e sementes de trigo (20 min no micro-ondas); a composição inicial era a das culturas-mãe de *Paramecium* e *Colpidium*;
  - K. Fukumori não lembra de adição intencional de bactérias, ao contrário do que previa o protocolo escrito antes do experimento (§18) e do que foi feito em Fukumori et al. (2015, *Ecology*). O mais provável é que tenham vindo com o meio das culturas, na inoculação dos ciliados. **Não escrever que foram adicionadas de propósito;** citar como comunicação pessoal (autorizada);
  - em aberto: se as manchas sem ciliado inoculado receberam meio das culturas-mãe.
- **Algas (K. Fukumori, 2026-12-24):** citar no Methods a *Chlamydomonas reinhardtii* NIES-2239 (NIES Culture Collection), 1 mL nas manchas sem semente, como em Livingston et al. (2017).
- **Limitação nova:** semente e cultura de alga podem ter trazido bactérias diferentes, então o efeito de seed pode misturar recurso e inóculo. É inferência nossa; não sabemos se a cultura de alga era axênica.
- **Metadados:** ORCID e afiliação de M. Kawachi incluídos em `.zenodo.json`, `49` e README do Zenodo.
- **Lista de autores (2026-12-25):** passa a oito nomes em `.zenodo.json`, `LICENSE`, `49` e README do Zenodo. Falta corrigir o registro v1.0 no Zenodo e o docx.
- Relatório (`21`) atualizado; falta o Methods do docx.

## 68. Data corrigida no ENA e docx atualizado (2026-12-27)

- **ENA:** as 352 amostras do PRJEB132693 passaram de `2013-07` para `2013-08-05/2013-08-08`: N3-9-9 editada no portal, H2-1-1 e as outras 350 por XML com a ação `MODIFY`. Os acessos ERS e SAMEA do recibo das 350 são os mesmos de 20/12. H2-1-1 e N2-10-10 conferidas no portal. O servidor de teste recusou o mesmo formato (erro do BioSamples). Passo a passo em `docs/ena_submission.md`. Resolve a pendência da §67.
- **Docx:** cópia nova em tracked changes, com autores, Methods (origem das bactérias, alga, datas, placas de reposição) e Discussion (distúrbio como troca de comunidades; limitação sobre semente e inóculo) atualizados conforme a §67. Resolve as pendências do docx e do Methods na §67.
- **Relatório (`21`):** renderizado sem erros com os textos da §67. Corrigido depois da renderização: na seção do predador, "About 744% of it runs through the prey" não tinha sentido, porque o efeito total é quase zero e as partes direta e indireta têm sinais opostos. O texto agora mostra os dois efeitos com IC de 95%, e a coluna `prop_of_total` saiu da tabela do A5. Renderizado de novo em 27/12, sem erros.
- **Zenodo:** a página do registro v1.0 lista os oito autores (corrigida em 25/12, conferida em 27/12). O `LICENSE` e o `.zenodo.json` dentro do zip da v1.0 têm a lista antiga; a v1.1 resolve.
- **Em aberto:** envio das leituras (o login no FTP voltou a funcionar em 27/12; falta só a autorização de S. Langenheder); perguntas a K. Fukumori (meio nas manchas sem ciliado, alga axênica, alga nas placas de reposição sem semente, raspagem do biofilme).

## 69. Respostas de K. Fukumori e nova versão do docx (2026-12-28)

- **Confirmado (comunicação pessoal, 2026-12-28):** o experimento foi feito no NIES; a cultura de *Chlamydomonas reinhardtii* NIES-2239 era axênica (a página da cepa no NIES também diz axênica, mas com a data de fevereiro de 2018, posterior ao experimento).
- **De memória, sem certeza:** as placas de reposição sem semente também receberam 1 mL de alga.
- **Não confirmado:** se o biofilme foi raspado de todas as placas na semana 6. Com base no protocolo de 2013, ela acha que uma de três paisagens foi amostrada nessa semana; as amostras sequenciadas vêm de duas paisagens por nível de distúrbio (H2, H3, N2 e N3), então o desenho descrito no texto foi mantido.
- **Limitação da §67 revista:** a parte da alga cai, porque a cultura era axênica. Fica só a semente, que pode ter levado bactérias apesar da esterilização; o efeito de seed pode não ser só de recurso.
- **Docx:** cópia nova em tracked changes com esses pontos no Methods e na Discussion.
- **Em aberto:** se as manchas sem ciliado receberam meio das culturas-mãe; envio das leituras (falta a autorização de S. Langenheder).
