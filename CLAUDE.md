# CLAUDE.md — japan-microcosm-bacteria

Compêndio de pesquisa do follow-up de Livingston et al. (2017, *J Anim Ecol* 86:501–510):
16S de bactérias na semana 6 do experimento de microcosmos de protistas
(2 níveis de distúrbio × 2 réplicas de paisagem × 10 × 10 manchas), 352 amostras.
`data/raw/` é gitignored: são dados inéditos de coautores.

Este arquivo foi criado em 23/10/2026 importando a memória do Claude Code
(`~/.claude/projects/-Users-diogoborgesprovete-GitHub-japan-microcosm-bacteria/memory/`).
O log corrido do projeto é `docs/phase1_plan.md`, com seções numeradas citadas abaixo.

## Como trabalhar aqui

- **Regra de parada:** só propor ou rodar análise nova se ela puder mudar uma frase do
  abstract ou responder a uma pergunta previsível de revisor. Diga explicitamente se passa
  no teste; se não passa, não rode. Ao fim de cada bloco, um checkpoint curto: o que mudou
  na história do artigo × o que foi só diagnóstico de modelo.
- **Relatório para ecólogos, não para mantenedores de pacote:** resultados e figuras
  primeiro; detalhes de identificação do modelo (modos posteriores, grades de alfa,
  variantes, falhas de LOO) vão para apêndice em linguagem simples.
- **Diagnóstico antes de interpretar:** R-hat, ESS e ajuste do modelo reportados antes de
  qualquer leitura ecológica.
- **Não encadear "próximos passos"** depois de cada resultado.
- Figuras com componentes categóricos usam paleta qualitativa de alto contraste
  (Okabe-Ito), nunca gradações de um matiz só — cinco verdes no varpart foram ilegíveis.
- Todo script R novo começa com a linha `ts()` do RStudio
  (`# Wed Oct 21 12:11:36 2026 ------------------------------`), depois o bloco de propósito.
  Não retro-carimbar scripts antigos sem pedido.

## Trabalhos longos

- Rodar de script autônomo com `nohup` e `disown`, conferindo que o PPID é 1 — tarefas em
  background morrem quando a sessão acaba (em 16/10/2026 um `nohup` morreu junto com o app).
- **Esperar a linha de saída no log, não `pgrep`:** o `pgrep -f` não casou com a linha de
  comando do R e causou rodada duplicada.
- A máquina de 18 núcleos só pode ser usada inteira à noite. Não iniciar trabalho longo
  enquanto o `pcps-sim` estiver rodando com 16 núcleos.

## Estado em 23/10/2026

- Matriz principal: **ASVs** (`PHASE1_DATA=asv` → `data/derived/phase1_inputs_asv.rds`,
  292 manchas). DADA2 gerou 1.429 ASVs, 8,1 M reads; validação contra OTUs passou
  (Procrustes/Mantel 0,96–0,99; db-RDA idêntico) e a validação OTU-vs-ASV saiu do manuscrito.
- Modelo de ocorrência principal: **Hmsc filogenético com profundidade de sequenciamento
  log** (stub `..._phyloml_depth_asv`, rho = 0,73; plano §61). O filogenético sem
  profundidade é `_nodepth` (rho = 0,72), ajustado via Hmsc-HPC (`~/.venvs/hmsc-hpc`,
  Python 3.12 + TensorFlow 2.21; ~2 h para 16 cadeias; importado por `analysis/43`).
  Sem filogenia e com Pagel's lambda vão no suplemento (S7–S8), sufixo `_nophylo`.
  CV e modelos com MEM ficam sem filogenia.
- **Sempre checar modos por cadeia antes de confiar em ajuste Hmsc de 4 cadeias:** um ajuste
  de 16 cadeias mostrou três modos (fração espacial do residual 0,41/0,28/0,19; WAIC igual).
  A partição espaço/codistribuição e o gradiente de idade da mancha trocam de sinal entre
  modos, logo não são resultados; só efeitos fixos, fração fixa, CV e db-RDA são robustos.
  Resumir modos com `analysis/26_hmsc_modes.R`. O usuário rejeitou truncar a grade de alfa.
- A fração espacial é reportada como faixa (0,13–0,24), não como número único; a fração
  fixa (~0,27) é a parte robusta.
- **Não expandir o Hmsc mais** (decidido em 18/10/2026): sensibilidade a k cancelada; modelo
  de contagens brutas só se o grupo Legionella virar central.
- sjSDM foi descartado (`anova()` dava partição inválida, plano §§11–12). gllvm NB
  (`analysis/40`) concorda só em direção; LCBD (`analysis/39`) está nos Results.
- Zenodo: pacote construído por `analysis/46_zenodo_package.R`
  (`output/zenodo/japan-microcosm-bacteria_v1.0.zip`, 214 MB), README com placeholders
  `[TO CONFIRM]` (autores/ORCIDs, e-mail, licença CC BY 4.0 + MIT sugerida, unidades de
  contagem de protistas e chl-a).
- E-mail de resultados **enviado** aos coautores em 23/10/2026 (report + manuscrito +
  suplemento; pede consentimento para ENA/Zenodo). Os Google Docs compartilhados ainda não
  foram atualizados para o modelo filogenético.

## Slides da reunião (24/10/2026)

- `slides/2026-10-27_hmsc_meeting.qmd` → HTML revealjs autocontido (~5,7 MB), tema
  `slides/theme.scss` (Okabe-Ito). Renderizar da raiz: `quarto render slides/2026-10-27_hmsc_meeting.qmd`.
  Números e figuras lidos via `manuscript/_setup.qmd` (mesmo código do manuscrito).
- Estrutura: resultados primeiro, um resultado por slide (título = frase do resultado):
  pergunta com diagrama da cascata → desenho (grades 4 × 10 × 10) → fotos do experimento →
  recurso/presas → cascata → sinal filogenético (ρ + λ) → distúrbio/espaço → mapa do LCBD →
  *Legionella* → o que se pode interpretar → "Decisions for today". Métodos (modelo,
  Hmsc-HPC, modos, CV, JSDM × db-RDA × LCBD) em backup vertical (seta ↓), texto maior.
- Silhuetas em `slides/phylopic/`: PhyloPic CC0 (*Paramecium*; *Colpidium* representado por
  *Tetrahymena*, mesma família; bactéria) e *Didinium* do IAN Symbol Library (CC BY-SA 4.0,
  com atribuição no slide).
- Fotos do experimento em `slides/photos/` (gitignored, material de coautores), extraídas de
  `Dropbox/Japan_bacteria_assembly_cascades/presentations/Ecolunch_2_27_14.pptx` (palestra do
  George, 27/02/2014). A dispersão era feita com escova interdental.
- O usuário aprovou a apresentação ("pode resolver várias dúvidas"). Pré-visualização no app:
  `.claude/launch.json` (servidor `slides`, porta 8765; não versionado).

## Próximo passo

Reunião com Catalina e Jasper em **terça 27/10/2026** — apresentar os slides acima e levar
`manuscript/discussion_outline.md`.

## Coautores e dados

- George Livingston saiu da academia (filho pequeno): não depender das respostas dele;
  direcionar dúvidas factuais também à Kayoko.
- Kayoko Fukumori está no NARO; confirmou os códigos de inoculação e a regra do Didinium;
  não tem registros de sequenciamento nem reads brutos.
- Silke Langenheder (Uppsala) liberou a pasta OneDrive com a corrida completa; ofereceu
  videochamada e perdeu contato com a bioinformata **Omneya Ahmed Osman** (confirmada pelo
  usuário), que fez a biblioteca e a bioinformática e deve ao menos entrar nos agradecimentos.
- Catalina Cuellar-Gempeler (Humboldt) e Jasper Leavitt (pós-doc dela) receberam os arquivos
  em `output/sharing/2026-10-23_catalina_jasper`.
- A pasta da Box com as análises do JAE 2017 é cloud-only e trava leitura: pedir ao usuário
  copiar os arquivos, não navegar.
- `data/raw` é inédito: nunca publicar, nunca commitar.

## Escrita

Relatório final = `.qmd` + HTML autocontido (`embed-resources: true`), em inglês, lendo
resultados de objetos salvos (`output/models`, `output/phase1`), não refazendo ajustes.
Perguntar antes de enviar qualquer coisa a coautores. Em texto sobre resultados, escrever
"interpret", nunca "read" ("what we can interpret from it").

## Limite de desenho

Distúrbio tem n = 2 paisagens por nível: efeitos de tratamento são descritivos. A inferência
central é de mancha dentro de paisagem. Declarar esse limite **de saída**, antes de tentar
variantes de modelo.
