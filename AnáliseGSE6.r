# ==============================================================================
# Análise de RNA-seq: GSE262787 (Nefrologia - Mus musculus)
# RNA-seq Analysis: GSE262787 (Nephrology - Mus musculus)
# ==============================================================================
# Grupos / Groups:
#   AKI     — GSM8178892, GSM8178893, GSM8178894, GSM8178895
#   UC      — GSM8178896, GSM8178897, GSM8178898, GSM8178899
#   pFUS_UC — GSM8178900, GSM8178901, GSM8178902, GSM8178903
#
# Pipeline:
# 1. Instalação e carregamento de pacotes
# 2. Preparação da anotação gênica (GTF → EnsDb)
# 3. Importação dos dados Salmon (.tabular) via tximport
# 4. Obtenção de metadados (GEO)
# 5. Criação do objeto DESeq2
# 6. Análise exploratória (PCA)
# 7. Exportação dos resultados
#
# Autor: Davi Mattos
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. INSTALAÇÃO E CARREGAMENTO DE PACOTES
# ------------------------------------------------------------------------------

if (!require("BiocManager", quietly = TRUE)) install.packages("BiocManager")

bioc_packages <- c("tximport", "ensembldb", "AnnotationHub", "DESeq2", "GEOquery")

for (pkg in bioc_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    BiocManager::install(pkg)
    library(pkg, character.only = TRUE)
  } else {
    library(pkg, character.only = TRUE)
  }
}

cat("✅ Todos os pacotes carregados com sucesso!\n\n")

# ------------------------------------------------------------------------------
# 2. PREPARAÇÃO DA ANOTAÇÃO GÊNICA (GTF → EnsDb)
# ------------------------------------------------------------------------------

cat("🔧 Preparando banco de dados Ensembl...\n")

# Mesmo GTF usado nos outros scripts (Mus musculus GRCm39 v115)
gtf_path    <- "~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/Mus_musculus.GRCm39.115.gtf.gz"
sqlite_path <- "Mus_musculus.GRCm39.115.sqlite"

if (!file.exists(gtf_path)) {
  stop(paste("❌ Arquivo GTF não encontrado em:", gtf_path))
}

if (!file.exists(sqlite_path)) {
  cat("📦 Criando banco de dados SQLite a partir do GTF...\n")
  cat("⚠️  Esta etapa pode levar 10–30 min dependendo do hardware...\n")

  tryCatch({
    ensDbFromGtf(
      gtf            = gtf_path,
      outfile        = sqlite_path,
      organism       = "Mus_musculus",
      genomeVersion  = "GRCm39",
      version        = 115
    )
    cat("✅ Banco de dados criado com sucesso!\n")

  }, error = function(e) {
    cat(paste("⚠️  Erro no método 1:", e$message, "\n"))
    cat("🔄 Tentando método alternativo...\n")

    if (grepl("\\.gz$", gtf_path)) {
      cat("📦 Extraindo arquivo GTF.gz...\n")
      gunzipped_path <- gsub("\\.gz$", "", gtf_path)
      system(paste("gunzip -c", gtf_path, ">", gunzipped_path))
      gtf_to_use <- gunzipped_path
    } else {
      gtf_to_use <- gtf_path
    }

    ensDbFromGtf(
      gtf           = gtf_to_use,
      outfile       = sqlite_path,
      organism      = "Mus musculus",
      genomeVersion = "GRCm39",
      version       = 115
    )

    if (exists("gunzipped_path") && file.exists(gunzipped_path)) unlink(gunzipped_path)
    cat("✅ Banco de dados criado com método alternativo!\n")
  })

} else {
  cat(paste("✅ Banco de dados já existe:", sqlite_path, "\n"))
  cat(paste("📏 Tamanho:", round(file.info(sqlite_path)$size / 1024 / 1024, 1), "MB\n"))
}

# Carregar EnsDb
cat("\n📂 Carregando banco de dados EnsDb...\n")
tryCatch({
  ensdb <- EnsDb(sqlite_path)
  cat("✅ EnsDb carregado com sucesso!\n")
  cat(paste("📊 Transcritos:", length(transcripts(ensdb)), "\n"))
  cat(paste("📊 Genes:", length(genes(ensdb)), "\n"))
}, error = function(e) {
  stop(paste("❌ Erro ao carregar EnsDb:", e$message))
})

# Criar tabela tx2gene (transcrito → gene)
tx_data <- transcripts(ensdb, return.type = "DataFrame")
tx2gene <- tx_data[, c("tx_id", "gene_id")]

cat("✅ tx2gene criado:", nrow(tx2gene), "transcritos mapeados\n\n")

# ------------------------------------------------------------------------------
# 3. IMPORTAR DADOS SALMON (.tabular) VIA TXIMPORT
# ------------------------------------------------------------------------------

# Ajuste o caminho para a pasta com os arquivos .tabular do GSE262787
quants_dir <- "~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/GSE262787 Salmon"  # ex: "~/Área de trabalho/.../SalmonGSE262787"

quant_files <- list.files(quants_dir,
                          pattern   = "\\.tabular$",
                          recursive = TRUE,
                          full.names = TRUE)

if (length(quant_files) == 0) {
  stop("❌ Nenhum arquivo .tabular encontrado! Verifique o caminho.")
}

sample_names        <- basename(dirname(quant_files))
names(quant_files)  <- sample_names

cat("✅ Arquivos do Salmon encontrados:\n")
for (i in seq_along(quant_files)) {
  cat(sprintf("   %2d. %s → %s\n", i, sample_names[i], basename(quant_files[i])))
}
cat("\n")

txi <- tximport(quant_files,
                type            = "salmon",
                tx2gene         = tx2gene,
                ignoreTxVersion = TRUE)

cat("✅ Dados importados com sucesso!\n")
cat("   Genes:", nrow(txi$counts), "| Amostras:", ncol(txi$counts), "\n\n")

# ------------------------------------------------------------------------------
# 4. OBTER METADADOS DO GEO
# ------------------------------------------------------------------------------

my_id <- "GSE262787"
cat("Baixando metadados do GEO para", my_id, "...\n")

geo  <- getGEO(my_id)
gse  <- geo[[1]]
pdata <- pData(gse)

cat("✅ Metadados carregados:\n")
cat("   Estudo:", my_id, "\n")
cat("   Amostras:", nrow(pdata), "\n\n")

# ------------------------------------------------------------------------------
# 5. PREPARAR DADOS PARA DESeq2
# ------------------------------------------------------------------------------

# Renomear colunas do txi para IDs do GEO
# IMPORTANTE: confirme que a ordem dos arquivos .tabular corresponde à ordem abaixo
colnames(txi$counts)    <- pdata$geo_accession
colnames(txi$abundance) <- pdata$geo_accession
colnames(txi$length)    <- pdata$geo_accession

samples_gsm <- c(
  "GSM8178891", "GSM8178892", "GSM8178893", "GSM8178894",  # AKI
  "GSM8178895", "GSM8178896", "GSM8178897", "GSM8178898",  # UC
  "GSM8178899", "GSM8178900", "GSM8178901", "GSM8178902"   # pFUS_UC
)

metadata <- data.frame(
  geo_accession = samples_gsm,
  row.names     = samples_gsm,
  grupo = c(
    rep("AKI",     4),
    rep("UC",      4),
    rep("pFUS_UC", 4)
  )
)

metadata$grupo <- factor(metadata$grupo)
metadata$grupo <- relevel(metadata$grupo, ref = "AKI")

cat("✅ Metadados preparados:\n")
print(table(metadata$grupo))
cat("\n")

# ------------------------------------------------------------------------------
# 5. VERSÃO SIMPLIFICADA (assumindo SRRs na ordem correta)
# ------------------------------------------------------------------------------

# Mapeamento fixo baseado na ordem dos arquivos
gsm_order <- c(
  "GSM8178891", "GSM8178892", "GSM8178893", "GSM8178894",  # AKI
  "GSM8178895", "GSM8178896", "GSM8178897", "GSM8178898",  # UC
  "GSM8178899", "GSM8178900", "GSM8178901", "GSM8178902"   # pFUS_UC
)

# Importar dados
txi <- tximport(quant_files,
                type            = "salmon",
                tx2gene         = tx2gene,
                ignoreTxVersion = TRUE)

# Aplicar nomes GSM na ordem correta
colnames(txi$counts)    <- gsm_order
colnames(txi$abundance) <- gsm_order
colnames(txi$length)    <- gsm_order

# Criar metadados
metadata <- data.frame(
  row.names = gsm_order,
  grupo = factor(rep(c("AKI", "UC", "pFUS_UC"), each = 4), 
                 levels = c("AKI", "UC", "pFUS_UC"))
)

# Criar DESeqDataSet
dds <- DESeqDataSetFromTximport(txi,
                                colData = metadata,
                                design  = ~ grupo)

cat("✅ DESeqDataSet criado com sucesso!\n")

# Pré-filtragem
keep <- rowSums(counts(dds) >= 10) >= 2
dds  <- dds[keep, ]
cat("Genes após filtragem:", nrow(dds), "\n")

cat("Executando análise DESeq2...\n")
dds <- DESeq(dds)
cat("✅ DESeq2 concluído!\n\n")

# PCA
cat("Gerando PCA...\n")
vsd      <- vst(dds, blind = FALSE)
pca_plot <- plotPCA(vsd, intgroup = "grupo")
print(pca_plot)

cat("✅ PCA gerado. Examine o gráfico para:\n")
cat("   1. Agrupamento de réplicas\n")
cat("   2. Separação entre AKI, UC e pFUS_UC\n")
cat("   3. Identificação de outliers\n\n")

# ------------------------------------------------------------------------------
# 7. EXPORTAÇÃO DOS RESULTADOS
# ------------------------------------------------------------------------------

export_txi_data <- function(txi, metadata = NULL, base_filename = "salmon_results") {
  cat("Exportando dados...\n")

  # Contagens brutas
  counts_df         <- as.data.frame(txi$counts)
  counts_df$gene_id <- rownames(txi$counts)
  counts_df         <- counts_df[, c("gene_id", colnames(txi$counts))]
  write.csv(counts_df, file = paste0(base_filename, "_counts.csv"), row.names = FALSE)

  # TPM
  if ("abundance" %in% names(txi)) {
    tpm_df         <- as.data.frame(txi$abundance)
    tpm_df$gene_id <- rownames(txi$abundance)
    tpm_df         <- tpm_df[, c("gene_id", colnames(txi$abundance))]
    write.csv(tpm_df, file = paste0(base_filename, "_tpm.csv"), row.names = FALSE)
  }

  # Comprimentos
  if ("length" %in% names(txi)) {
    length_df         <- as.data.frame(txi$length)
    length_df$gene_id <- rownames(txi$length)
    length_df         <- length_df[, c("gene_id", colnames(txi$length))]
    write.csv(length_df, file = paste0(base_filename, "_lengths.csv"), row.names = FALSE)
  }

  # Metadados
  if (!is.null(metadata)) {
    write.csv(metadata, file = paste0(base_filename, "_metadata.csv"))
  }

  cat("✅ Exportação concluída!\n")
  cat("   -", paste0(base_filename, "_counts.csv"), "\n")
  cat("   -", paste0(base_filename, "_tpm.csv"), "\n")
  cat("   -", paste0(base_filename, "_lengths.csv"), "\n")
  cat("   -", paste0(base_filename, "_metadata.csv"), "\n")
}

export_txi_data(txi, metadata, "GSE262787_analysis")

# ------------------------------------------------------------------------------
# 8. VERIFICAÇÃO FINAL
# ------------------------------------------------------------------------------

check_exported_files <- function(base_filename) {
  cat("\nVerificando arquivos exportados...\n")

  files <- paste0(base_filename, c("_counts.csv", "_tpm.csv", "_lengths.csv", "_metadata.csv"))

  for (file in files) {
    if (file.exists(file)) {
      cat(sprintf("✅ %s — %.2f KB\n", basename(file), file.info(file)$size / 1024))
    } else {
      cat(sprintf("⚠️  %s — Não encontrado\n", basename(file)))
    }
  }
}

check_exported_files("GSE262787_analysis")

# ------------------------------------------------------------------------------
# 9. PRÓXIMOS PASSOS
# ------------------------------------------------------------------------------

cat("\n", strrep("=", 70), "\n")
cat("ANÁLISE CONCLUÍDA! Próximos passos:\n")
cat(strrep("=", 70), "\n\n")
cat("1. Inspecione o PCA para identificar outliers\n")
cat("2. Rode o script AnáliseGSE262787.r para análise diferencial completa\n")
cat("   (os arquivos _counts.csv e _tpm.csv gerados aqui são a entrada)\n\n")
cat("Comparações disponíveis no próximo script:\n")
cat("   results(dds, contrast = c('grupo', 'UC',     'AKI'))\n")
cat("   results(dds, contrast = c('grupo', 'pFUS_UC','AKI'))\n")

# ------------------------------------------------------------------------------
# FIM DO SCRIPT / END OF SCRIPT
# ------------------------------------------------------------------------------
