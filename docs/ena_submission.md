# Depósito das leituras brutas no ENA

Guia para o depósito das leituras do 16S (rodada completa AHWAP, 352 amostras) no European Nucleotide Archive. Só começar depois da autorização de todos os coautores, em especial da Silke Langenheder, cujo laboratório gerou os dados.

## 0. Antes de começar

- [ ] Autorização por escrito (email) de todos os coautores para o depósito.
- [ ] Data de liberação: o ENA mantém o estudo privado até a data escolhida (no máximo 2 anos, renovável). Usar a data prevista de publicação.
- [ ] Confirmar os campos marcados `TO_CONFIRM` em `analysis/34_ena_prepare.R`:
  - data da coleta da semana 6: definida como `2013-08-05/2013-08-08` em 22/12/2026 (as 352 amostras registradas em 20/12 com "2013-07" foram corrigidas em 27/12/2026; ver "Corrigir amostras já registradas" na seção 2);
  - latitude e longitude do NIES (Tsukuba), em graus decimais;
  - os três termos ENVO (contexto amplo, contexto local e meio ambiental).
- [ ] Java 17 ou mais recente (`java -version`).
- [ ] Webin-CLI: baixar o `.jar` mais recente em https://github.com/enasequence/webin-cli/releases/latest e salvar como `tools/webin-cli.jar`. A pasta `tools/` fica fora do git.

## 1. Conta e estudo (portal Webin)

1. Criar uma conta em https://www.ebi.ac.uk/ena/submit/webin/. O usuário tem a forma `Webin-NNNNN`.
2. Registrar o estudo (*Register Study*): título e resumo do projeto, data de liberação e, se quiser, os coautores. Anotar o número de acesso, da forma `PRJEBnnnnn`.

## 2. Amostras

1. Gerar os arquivos com o número de acesso do estudo:

   ```bash
   Rscript analysis/34_ena_prepare.R PRJEBnnnnn
   ```

   O script confere o MD5 de todos os FASTQ contra o `checksums.md5` da corrida e gera, em `data/derived/ena/`:
   - `samples_ERC000025.tsv`: uma linha por amostra, no checklist "GSC MIxS miscellaneous natural or artificial environment" (ERC000025), organismo "aquatic metagenome" (táxon 1169740);
   - `manifests/<amostra>.txt`: um manifesto do Webin-CLI por amostra;
   - `file_md5.tsv`: o MD5 de cada arquivo.
2. No portal Webin, em *Register Samples*, baixar a planilha do checklist ERC000025, colar as colunas de `samples_ERC000025.tsv` e enviar. O `sample_alias` (por exemplo, `N2-1-1`) é o que liga as amostras às leituras.

### Corrigir amostras já registradas

A planilha do portal só registra amostras novas; não reenviar a planilha para corrigir. A documentação do ENA descreve dois caminhos:

- **Uma amostra:** no portal, *Samples Report* → *Action* → *Edit sample XML* → *Save*. Buscar pelo acesso `ERS...`, não pelo alias.
- **Em lote:** um XML com a ação `MODIFY` e o `accession`, o `alias` e todos os atributos de cada amostra (a documentação não diz se atributos omitidos são apagados), enviado com:

  ```bash
  curl -u Webin-NNNNN -X POST 'https://www.ebi.ac.uk/ena/submit/webin-v2/submit' -H 'Accept: application/xml' -H 'Content-Type: application/xml' -T arquivo.xml -o recibo.xml
  ```

  Enviar primeiro uma só amostra e conferir no portal. No servidor de teste (`wwwdev`), o `MODIFY` falhou com "Failed to submit samples to BioSamples" em 27/12/2026, embora o mesmo formato tenha funcionado no servidor real. No recibo, conferir `success="true"` e se os acessos ERS e SAMEA são os mesmos do registro.

## 3. Leituras (Webin-CLI)

```bash
export WEBIN_USER=Webin-NNNNN
zsh analysis/35_ena_submit.sh validate        # confere tudo, não envia nada
zsh analysis/35_ena_submit.sh submit test     # envio de teste (não arquiva)
zsh analysis/35_ena_submit.sh submit          # envio definitivo
```

- A senha é pedida no terminal e não fica salva.
- Os relatórios ficam em `data/derived/ena/webin_out/` e o resumo em `data/derived/ena/webin_<modo>.log`.
- Se alguma amostra falhar, ler o log dela, corrigir e rodar de novo. As amostras já enviadas são rejeitadas como duplicadas, e é só ignorar essas linhas.

## 4. Depois do depósito

1. Anotar os números de acesso (estudo PRJEB, amostras ERS e corridas ERR) no manuscrito, na seção *Data availability*.
2. Conferir a reprodução a partir do arquivo público. Quando o estudo for liberado, ou com o link de revisor:

   ```bash
   Rscript analysis/30_dada2.R fetch PRJEBnnnnn
   DADA2_RAW=data/raw/ena_PRJEBnnnnn Rscript analysis/30_dada2.R prep 8
   DADA2_RAW=data/raw/ena_PRJEBnnnnn Rscript analysis/30_dada2.R run 260 190 16
   ```

   O modo `fetch` baixa os arquivos como foram enviados (`submitted_ftp`), confere o MD5 informado pelo ENA e os renomeia no padrão `Sample_<amostra>_<ERR>_L001_R1_001.fastq.gz` lido pelo pipeline. Ele ainda não foi testado com dados reais, porque o estudo não existe. Testar logo após o depósito.

## Observações

- **Arquivos fora do depósito:** a pasta "Undetermined" e os arquivos do piloto de 2014 (corrida A7Y52) não entram. Se a Silke quiser incluir o piloto, ele vira um segundo conjunto de manifestos.
- **Valores fixos dos manifestos:** `INSTRUMENT Illumina MiSeq`, `LIBRARY_STRATEGY AMPLICON`, `LIBRARY_SOURCE METAGENOMIC`, `LIBRARY_SELECTION PCR` e `INSERT_SIZE 465`, conforme a documentação do Webin-CLI (ena-docs.readthedocs.io, conferida em 22/10/2026).
