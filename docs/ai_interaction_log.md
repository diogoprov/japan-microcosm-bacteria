# AI interaction log

This log documents the use of generative AI in this project, as declared in
the AI disclosure statement of the manuscript (AIdIT framework; Drobniak et
al. 2026) and as required by CNPq Ordinance No. 2,664 of 6 March 2026,
Art. 9, I(c), which asks authors to state the AI tool used and its purpose
in every phase of the research.

## Tool

| Field | Value |
|---|---|
| Engine | Claude Opus 5.5 (Anthropic), model id `claude-opus-5-5` |
| Interface | Claude Code (desktop app), with file, shell, browser and Gmail/Drive access granted by the first author |
| Period | 2026-10-15 to 2026-12-20 |
| Sessions | 3 (ids `0b29656e`, `ecf7c6d2`, `5969c992`); the same engine in all of them |
| Operator | Diogo B. Provete, who issued every prompt and approved every step |

The full session transcripts are kept by the first author and are available
upon request. They are not deposited because they contain correspondence with
co-authors, personal remarks and access links. The prompts below are a
representative, verbatim selection (most in Portuguese, the operator's
language); prompts that only asked for status ("qual o ETA?"), pushes or
file openings are omitted.

## How the AI was used

The AI worked as an agent on the operator's computer: it read files and
e-mails the operator pointed to, wrote and ran R and shell scripts, launched
long model fits, and drafted text. The working rules, set by the operator
before or during the project, were:

- no analysis is interpreted before convergence (R-hat, ESS, divergences) and
  model fit are checked;
- long analyses and large rewrites are confirmed with the operator first, and
  a new analysis is run only if it could change a sentence of the abstract;
- no reference, DOI, author list or page number is written unless checked
  against the publication, Crossref, PubMed or the publisher's page; unverified
  items are left as `[CITAR: ...]` placeholders;
- raw data are read-only and stay out of the public repository;
- e-mails are drafted only; the operator reads, edits and sends them.

## Log by phase

### 1. Conception and analysis plan (2026-10-15)

AIdIT uses: identifying appropriate methods, protocol generation/review,
summarising multiple data sources.

> "estes são dados do experimento do artigo do George livington 2017 j animal
> ecol, e deveria ser um follow-up natural, mas nunca consegui analisar os
> dados. inspecione a pasta, vasculhe os emails sobre o assunto no meu gmail
> e proponha [...]"

> "Draft the detailed Phase 1 plan using sjSDM (internal structure), with
> db-RDA as a complement, and show it to me before running anything."

The AI read the data folder and the 2013–2016 e-mail threads and proposed a
phased plan (`docs/phase1_plan.md`). The research question and the
experimental design are those of the 2013 experiment (Livingston et al.
2017); the operator approved, changed or rejected each step of the plan.

### 2. Data curation and QC (2026-10-15 to 2026-10-21)

AIdIT uses: data cleaning, data cross-checking, summarising multiple data
sources.

> "Pode começar a Fase 0: monte o compendium, faça a curadoria e o QC e me
> mostre o relatório antes de modelar."

> "a Kayoko mandou mais um email e mais uma pasta"

The AI wrote the curation and QC scripts (`analysis/01`–`03`) and reconciled
sample labels, inoculation codes and the experimental notes sent by
co-authors. Open questions were sent to the co-authors who ran the experiment
and answered by them; no metadata were inferred by the AI without that
confirmation.

### 3. Statistical modelling (2026-10-15 to 2026-10-22)

AIdIT uses: new code generation, refining existing code, statistical model
formulation, comparing multiple approaches, error management.

> "e se usássemos outro algoritmo pra o JSDM? o problema parece ser o pacote?"

> "Run the main presence/absence model in Hmsc (4 chains, 2500 transient, 250
> samples, thin 10) with nohup, then report the diagnostics (R-hat, ESS, model
> fit) before any interpretation."

> "porque vc tá usando WAIC ao invés de PSIS-LOO ?"

> "às vezes eu sinto que entramos num rabbit role com o HMSC..."

> "não faz sentido calcular Pagel's lambda e K de blomberg... temos de ficar
> com um ou outro"

The AI wrote the model scripts (Hmsc, brms hurdle models, db-RDA, MEMs,
cross-validation, phylogenetic signal) and ran them. Model choices were
proposed by the AI and decided by the operator: sjSDM was dropped after its
variance partition failed a check; the operator rejected truncating the
Hmsc alpha grid, asked for PSIS-LOO instead of WAIC, set the stop rule for
further Hmsc variants, and asked to keep a single phylogenetic-signal
statistic (Pagel's λ).

### 4. Reprocessing of raw reads (2026-10-21 to 2026-10-22)

AIdIT uses: new code generation, data cleaning, data cross-checking,
comparing multiple approaches.

> "e sim, temos de processar tudo com o DADA2 e conferir se as ASVs
> reproduzem a tabela de OTUs... melhor ter certeza e uma análise consolidada
> do que ter de rodar tudo de novo no meio da revisão do artigo"

> "sim, inclua o agrupamento a 97% no plano com o DECIPHER"

> "sim, instale o IQ-TREE, ele é o industry standard hoje em dia, e siga com
> ele"

The AI wrote the DADA2, validation, BLAST and phylogeny scripts
(`analysis/30`–`32`) and the ENA submission workflow (`analysis/34`–`35`).
The raw reads were downloaded and md5-checked; the ASV table was validated
against the original OTU table before it replaced it (Procrustes and Mantel
r 0.96–0.99).

### 5. Figures (2026-10-18 to 2026-10-22)

AIdIT uses: code generation for visuals, review of visual aesthetics.

> "não daria pra substituir as tabelas com um monte de números por figuras?
> tipo no varpart e db-RDA"

> "ficou muito boa, mas a figura pode ficar ótima, vamos fazer esse plot
> https://yulab-smu.top/treedata-book/chapter7.html#msaplot [...]"

> "ah, po, faltou a escala dos branch lengths nas figuras"

All figures are drawn by R code (ggplot2, ggtree) from the data; no image was
generated by the AI.

### 6. Writing (2026-10-19 to 2026-10-22)

AIdIT uses: text generation based on prompts, text editing for
style/grammar/spelling, identification of literature to cite, bibliography
management.

> "ok, comece o esboço do manuscrito, focando em Methods e results, inclua as
> figuras no texto, salve em docx , mas não faça a discussão, faça um
> abstract ao invés disso."

> "encontre e insira a citação e refs que falta dos pacotes e software"

The AI drafted the Methods, Results, Abstract and Supplement from the
analysis outputs, and the analysis report (`analysis/21_phase1_report.qmd`).
No Introduction or Discussion was drafted by the AI up to this point (for the
Discussion, see phase 9). Every reference was
checked against Crossref, PubMed, the publisher's page or a PDF supplied by
the operator.

### 8. Further analyses (2026-10-23 to 2026-12-20)

AIdIT uses: statistical model formulation, new code generation, refining
existing code, comparing multiple approaches, error management.

> "sim, rode o LCBD + brms e programe o gllvm para rodar de madrugada hoje."

> "não, vamos usar o modelo com filogenia como principal, rode o resto das
> análises nele e coloque o modelo sem filogenia no mat suppl."

> "sim, acho que é justamente isso que ela quer: ver se essa rota bactéria ->
> ciliado explica em parte ao menos o resíduo. escreva o plano e o script do
> brms e vamos rodar amanhã [...]"

> "qual análise poderia ser feita pra testar H2?"

> "rode a H2 e siga com a discussão em seguida"

The AI wrote and ran the LCBD and gllvm analyses (`analysis/39`, `40`), the
phylogenetic Hmsc model fitted with Hmsc-HPC (`analysis/43`), the test of the
bacteria-to-ciliate route (`analysis/47`) and the spillover test (H2,
`analysis/48`). The hypotheses came from the co-authors (C. Cuellar-Gempeler
for the bacteria-to-ciliate route); the decision rules of `47` and `48` were
fixed in the plan before the models were run, and both hypotheses were
reported as not supported. The operator chose the phylogenetic model as the
main model.

### 9. Writing and journal formatting (2026-12-19 to 2026-12-20)

AIdIT uses: text generation based on prompts, text editing for
style/grammar/spelling, identification of literature to cite, bibliography
management.

> "leia o email e o docx nos downloads que a Catalina e Jasper trabalharam.
> atualize o M&M de acordo com a memória do projeto, inclua os autores e
> afiliações. Depois vamos fechar a discussão, como a Catalina pediu [...]"

> "tira a H2 e segue com a discussão, buscando literature nos conectores e
> OpenAlex tb."

> "como ficou o texto? coloque nas normas da Mol Ecol, que estão no
> downloads [...]"

> "escreva a cover letter pra Mol Ecol."

In the co-authors' Word draft, as tracked changes, the AI updated the Methods,
wrote the Results for H2 and H3, and drafted the Discussion from the
co-authors' notes and the analysis outputs. The Introduction was written by
C. Cuellar-Gempeler and J. Leavitt; the AI only formatted its citations,
corrected typing errors, verified its references and added them to the list,
and filled one placeholder sentence with examples taken from two of the cited
reviews. The AI also rewrote the Abstract to the 250-word limit of
*Molecular Ecology*, formatted the manuscript to the journal's guidelines, and
drafted the cover letter. Author contributions and the conflict-of-interest
statement were dictated by the operator. Every reference added was checked in
OpenAlex and Crossref; two citations that could not be found were left as
`[CITAR: ...]` placeholders for the co-authors.

> "o data analysis segue o Davis & Kay e Zuur & Ieno? e o BARG pra parte
> Bayesiana do MHSC?"

> "sim, faça o texto e todas as 8 pendencias. Use scholar gateway pra ler os
> artigos"

The AI checked the Data analysis against Davis & Kay (2023), Zuur & Ieno
(2016), and the BARG (Kruschke 2021), listed eight gaps, wrote
`analysis/50_model_checks.R` (collinearity, posterior predictive checks and
residuals of the occurrence model, power-scaling prior sensitivity of the
brms models, refits with wider priors), and added the text to the Methods,
Results, and Supplementary Information. The operator decided that the Hmsc
priors would be justified rather than varied.

### 10. Data and code deposits (2026-10-22 to 2026-12-20)

AIdIT uses: new code generation, data cross-checking, error management.

> "sim, vamos para o depósito no ENA, me de o passo-a-passo. temos de
> depositar os dados e scripts no zenodo tb com zen4R a partir do github"

> "mantém MIT pro código. já tornei o repo publico no github, faça a tag e já
> liguei a integração do repo com zenodo. publique a release."

The AI prepared the ENA sample sheet and read manifests (`analysis/34`), the
Webin-CLI submission script (`analysis/35`), the Zenodo metadata
(`.zenodo.json`) and the Zenodo deposit script (`analysis/49`), and created
the v1.0 release at the operator's request. The operator registered the ENA
study and samples in the Webin portal and typed all passwords; tokens and
passwords were never handled by the AI.

### 11. AI disclosure statement (2026-12-20)

> "Para o uso de IA, siga o AIdit, use o shinyapp para preencher a
> declaração, e faça o AI interaction log.md"

The statement in the manuscript follows the wording that the AIdIT generator
produces (Shiny app in `code/app.R` of github.com/szymekdr/AI_reporting). The
app itself was not run by the AI; its answers (engine, uses, the three
yes/no questions, and the free-text comments) are stored in
`docs/aidit_state.xml`, which can be loaded into the app ("Load from XML") to
regenerate and check the text.

### 12. Correspondence (2026-10-16 to 2026-12-20)

The AI drafted e-mails to co-authors (including the requests for written
authorisation to deposit the data) and to the ENA helpdesk from the operator's
instructions. The
operator edited and sent them; the AI never sent a message.

## Errors caught during human review

Recorded here because the disclosure states that the authors verified the
AI's output.

| Date | Error | How it was caught | Fix |
|---|---|---|---|
| 2026-10-15 | sjSDM variance partition gave invalid fractions | AI check of the partition | method dropped, Hmsc used |
| 2026-10-17 | Hmsc default alpha grid did not converge | R-hat/ESS diagnostics | fine alpha grid; 16-chain fit revealed three posterior modes, reported as such |
| 2026-10-21 | Monitor job used a wrong process pattern and started a duplicate DADA2 run | operator noticed the duplicate | runs killed, outputs cleared, single relaunch |
| 2026-10-22 | A reference (Nearing et al. 2018) first written from memory | reference rule; checked against PubMed | replaced with the verified record |
| 2026-10-22 | Reference names misassigned in the Legionellaceae tree | visual check of the figure | label mapping fixed |
| 2026-10-22 | Pagel's λ with posterior SD as measurement error hit the bound (λ = 1, p = 1) | AI diagnostic; shrunken posterior means make the error term double-count | measurement-error version discarded |
| 2026-10-24 | "read" used for interpreting results in the slides | operator | replaced by "interpret" throughout |
| 2026-12-20 | ENA `submit test` run against the test server, which does not know studies and samples registered in production | Webin-CLI errors | switched to validation against production |
| 2026-12-20 | Submission script exited silently (shell assignment under `set -e`) | operator saw no output | script fixed and checked |
| 2026-12-20 | Six libraries with empty FASTQ files failed validation | Webin-CLI validation | registered as samples without runs |
| 2026-12-20 | Methods of H2 said neighbours were counted on "400 patches of each landscape" (100 per landscape) | AI check during journal formatting | corrected |
| 2026-12-20 | Two Introduction citations (Ye et al. 2023; Holyoak 2008) not found, and one cited with the wrong year | reference check in OpenAlex/Crossref | left as `[CITAR]` for the co-authors; year corrected |
| 2026-12-20 | Author contributions first drafted from inferred roles | flagged by the AI as unconfirmed | roles dictated by the operator |

## References

Drobniak SM, Cendrowska-Pek M, Gudowska A, Janas K, Podkowa P, Skorb K,
Gronowska M, Oleś W, Bikmurzina F, Boroń N, Zagalska-Neubauer M, Nakagawa S,
Łagisz M, Arct A, Rutkowska J (2026) A systematic map of generative AI
guidelines and reporting in ecology and evolutionary biology: towards the
framework of AI disclosure for Improved Transparency (AIdIT). *Research
Integrity and Peer Review* 11: 57. doi:10.1186/s41073-026-00230-1

Conselho Nacional de Desenvolvimento Científico e Tecnológico (2026)
Portaria CNPq nº 2.664, de 6 de março de 2026. Institui a Política de
Integridade na Atividade Científica do CNPq. *Diário Oficial da União*,
11 March 2026, Seção 1, p. 4.
