# ==============================================================================
# ANÁLISE DE DADOS DE RNA-SEQ - ESTUDO GSE262787
# RNA-SEQ DATA ANALYSIS - GSE262787 STUDY
# ==============================================================================
# Organismo: Mus musculus
# Grupos: AKI | UC (AKI + CTM cordão umbilical) | pFUS_UC (AKI + CTM guiadas por FUS)
# Amostras: GSM8178892–8178899 (AKI/UC) | GSM8178900–8178903 (pFUS_UC)
# ==============================================================================

# ==================== CONFIGURAÇÃO INICIAL / INITIAL SETUP ====================

library(tidyverse)
library(GEOquery)
library(DESeq2)
library(tximport)
library(factoextra)
library(FactoMineR)
library(pheatmap)
library(EnhancedVolcano)
library(clusterProfiler)
library(org.Mm.eg.db)
library(dplyr)
library(dendextend)
library(ggrepel)
library(patchwork)

# ==================== IMPORTAR METADADOS DO GEO / IMPORT GEO METADATA ====================

id <- 'GSE262787'

gse <- getGEO(id)
gse <- gse[[1]]
pdata <- pData(gse)

# ==================== PREPARAR METADADOS / PREPARE METADATA ====================

samples_gsm <- c(
  "GSM8178891", "GSM8178892", "GSM8178893", "GSM8178894",  # AKI
  "GSM8178895", "GSM8178896", "GSM8178897", "GSM8178898",  # UC
  "GSM8178899", "GSM8178900", "GSM8178901", "GSM8178902"   # pFUS_UC
)

mdados <- data.frame(
  geo_accession = samples_gsm,
  row.names = samples_gsm
)

mdados$grupo <- factor(c(
  rep("AKI",     4),
  rep("UC",      4),
  rep("pFUS_UC", 4)
), levels = c("AKI", "UC", "pFUS_UC"))

# ==================== CARREGAR DADOS DE EXPRESSÃO / LOAD EXPRESSION DATA ====================

# Português: Carregar dados de contagem (counts) e TPM
# English: Load count data and TPM

# 1. DADOS DE CONTAGEM / COUNT DATA
# Caminho para os arquivos .tabular do Salmon
base_path <- "~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/GSE262787 Salmon/Salmon quant on collection 29: transcript quantification"

# Buscar arquivos .tabular
tabular_files <- list.files(base_path, pattern = "\\.tabular$", full.names = TRUE)
file_names <- tools::file_path_sans_ext(basename(tabular_files))

# Verificar número de arquivos
if (length(tabular_files) != length(samples_gsm)) {
  cat("⚠️ Aviso: Número de arquivos .tabular (", length(tabular_files), 
      ") diferente de GSMs (", length(samples_gsm), ")\n")
  cat("Arquivos encontrados:\n")
  print(file_names)
  cat("\nUsando apenas os primeiros", length(tabular_files), "GSMs\n")
  samples_gsm <- samples_gsm[1:length(tabular_files)]
  mdados <- mdados[samples_gsm, ]
}

# Nomear arquivos com GSMs
names(tabular_files) <- samples_gsm

# ==================== CRIAR tx2gene ====================

gtf_path <- "~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/Mus_musculus.GRCm39.115.gtf.gz"
sqlite_path <- "Mus_musculus.GRCm39.115.sqlite"

if (!file.exists(sqlite_path) && file.exists(gtf_path)) {
  cat("📦 Criando banco de dados SQLite a partir do GTF...\n")
  library(ensembldb)
  ensDbFromGtf(gtf_path, outfile = sqlite_path, organism = "Mus_musculus")
}

library(ensembldb)
ensdb <- EnsDb(sqlite_path)
tx_data <- transcripts(ensdb, return.type = "DataFrame")
tx2gene <- tx_data[, c("tx_id", "gene_id")]

cat("✅ tx2gene criado:", nrow(tx2gene), "transcritos\n")

# ==================== IMPORTAR DADOS SALMON COM TXIMPORT ====================

txi <- tximport(
  tabular_files,
  type = "salmon",
  tx2gene = tx2gene,
  ignoreTxVersion = TRUE
)

cat("\n✅ Dados Salmon importados com sucesso!\n")
cat("   Genes:", nrow(txi$counts), "| Amostras:", ncol(txi$counts), "\n")

# Renomear colunas para GSM
colnames(txi$counts) <- names(tabular_files)
colnames(txi$abundance) <- names(tabular_files)
colnames(txi$length) <- names(tabular_files)

# ==================== VERIFICAÇÃO E PRÉ-PROCESSAMENTO ====================

counts <- round(txi$counts)
storage.mode(counts) <- "integer"

# Verificar correspondência
all(colnames(counts) == rownames(mdados))

cat("\n✅ Verificação concluída:\n")
cat("   Genes:", nrow(counts), "\n")
cat("   Amostras:", ncol(counts), "\n")
cat("   Grupos:\n")
print(table(mdados$grupo))

# ==================== PIPELINE DESEQ2 / DESEQ2 PIPELINE ====================

# 1. Criar objeto DESeqDataSet
dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = mdados,
  design = ~ grupo
)

# 2. Pré-filtragem
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
cat("Genes após filtragem:", nrow(dds), "\n")

# 3. Executar DESeq2
dds <- DESeq(dds)

# 4. Transformação VST
vsd <- vst(dds, blind = FALSE)

# 5. Extrair resultados
res_UC <- as.data.frame(results(dds, contrast = c("grupo", "UC", "AKI")))
res_pFUS <- as.data.frame(results(dds, contrast = c("grupo", "pFUS_UC", "AKI")))

cat("\nUC vs AKI — genes com padj < 0.05:", sum(res_UC$padj < 0.05, na.rm = TRUE), "\n")
cat("pFUS_UC vs AKI — genes com padj < 0.05:", sum(res_pFUS$padj < 0.05, na.rm = TRUE), "\n")

# ==================== ANOTAÇÃO DE GENES / GENE ANNOTATION ====================

library(org.Mm.eg.db)
library(clusterProfiler)

gene_anno <- bitr(
  rownames(res_UC),
  fromType = "ENSEMBL",
  toType = c("SYMBOL", "ENTREZID"),
  OrgDb = org.Mm.eg.db
)

# Anotar UC vs AKI
res_UC <- res_UC %>%
  rownames_to_column("ENSEMBL") %>%
  left_join(gene_anno, by = "ENSEMBL") %>%
  na.omit()

# Anotar pFUS_UC vs AKI
res_pFUS <- res_pFUS %>%
  rownames_to_column("ENSEMBL") %>%
  left_join(gene_anno, by = "ENSEMBL") %>%
  na.omit()

# ==================== FILTRAGEM DE DEGs / DEG FILTERING ====================

# UC vs AKI
padjres_UC_1.0  <- res_UC %>% filter(abs(log2FoldChange) > 1.0  & padj < 0.05)
padjres_UC_1.25 <- res_UC %>% dplyr::filter(abs(log2FoldChange) > 1.25 & padj < 0.05)
padjres_UC_1.5  <- res_UC %>% filter(abs(log2FoldChange) > 1.5  & padj < 0.05)
padjres_UC_2.0  <- res_UC %>% filter(abs(log2FoldChange) > 2.0  & padj < 0.05)

# pFUS_UC vs AKI
padjres_pFUS_1.0  <- res_pFUS %>% filter(abs(log2FoldChange) > 1.0  & padj < 0.05)
padjres_pFUS_1.25 <- res_pFUS %>% dplyr::filter(abs(log2FoldChange) > 1.25 & padj < 0.05)
padjres_pFUS_1.5  <- res_pFUS %>% filter(abs(log2FoldChange) > 1.5  & padj < 0.05)
padjres_pFUS_2.0  <- res_pFUS %>% filter(abs(log2FoldChange) > 2.0  & padj < 0.05)

# Criar diretório para resultados / Create directory for results
results_dir <- "GSE262787_Results"
if (!dir.exists(results_dir)) {
  dir.create(results_dir)
  cat("✅ Diretório criado / Directory created:", results_dir, "\n")
}

# Função para exportar consistentemente / Function for consistent export
export_degs <- function(res_data, filename) {
  write.csv(
    res_data[, c("ENSEMBL", "SYMBOL", "ENTREZID", "log2FoldChange", "pvalue", "padj")],
    filename,
    row.names = FALSE
  )
}

export_degs(padjres_pFUS_1.25, "GSE6DEG_LFC1.25.csv")

cat("\n=== DEGs UC vs AKI ===\n")
cat("LFC > 1.0:", nrow(padjres_UC_1.0), "\n")
cat("LFC > 1.25:", nrow(padjres_UC_1.25), "(SELECIONADO)\n")
cat("LFC > 1.5:", nrow(padjres_UC_1.5), "\n")
cat("LFC > 2.0:", nrow(padjres_UC_2.0), "\n")

cat("\n=== DEGs pFUS_UC vs AKI ===\n")
cat("LFC > 1.0:", nrow(padjres_pFUS_1.0), "\n")
cat("LFC > 1.25:", nrow(padjres_pFUS_1.25), "(SELECIONADO)\n")
cat("LFC > 1.5:", nrow(padjres_pFUS_1.5), "\n")
cat("LFC > 2.0:", nrow(padjres_pFUS_2.0), "\n")

# ==================== EXPORTAÇÃO DE RESULTADOS / RESULTS EXPORT ====================

expr_table <- assay(vsd) %>%
  as.data.frame() %>%
  rownames_to_column("ENSEMBL") %>%
  left_join(gene_anno, by = "ENSEMBL") %>%
  dplyr::select(ENSEMBL, SYMBOL, everything())

write.csv(expr_table, "GSE262787_Expressao_Transformada_VST.csv", row.names = FALSE)
write.csv(padjres_UC_1.25,   "GSE262787_DEG_UC_LFC1.25.csv",   row.names = FALSE)
write.csv(padjres_pFUS_1.25, "GSE262787_DEG_pFUS_LFC1.25.csv", row.names = FALSE)

cat("\n✅ Arquivos exportados:\n")
cat("   - GSE262787_Expressao_Transformada_VST.csv\n")
cat("   - GSE262787_DEG_UC_LFC1.25.csv\n")
cat("   - GSE262787_DEG_pFUS_LFC1.25.csv\n")

# ==================== PCA COM TPM (como no GSE59958) ====================

# Português: PCA com dados TPM para visualizar estrutura global
# English: PCA with TPM data to visualize global structure

# Carregar TPM (ajuste o caminho se necessário)
tpm_path <- "GSE262787_analysis_tpm.csv"

# Se o arquivo não existir, criar a partir do txi
if (!file.exists(tpm_path)) {
  cat("📦 Criando arquivo TPM...\n")
  tpm_matrix <- txi$abundance
  tpm_export <- as.data.frame(tpm_matrix) %>%
    rownames_to_column("gene_id")
  write.csv(tpm_export, tpm_path, row.names = FALSE)
  cat("✅ Arquivo TPM criado:", tpm_path, "\n")
}

# Carregar TPM
tpm <- read.csv(tpm_path)
tpm <- column_to_rownames(tpm, var = 'gene_id')

# Verificar correspondência de amostras
all(colnames(tpm) == rownames(mdados))

# Executar PCA
pca <- PCA(t(tpm), graph = FALSE)

# Visualização PCA (mesmo estilo do GSE59958)
PCAPLOT_TPM <- fviz_pca_ind(pca, 
                            title = '',
                            geom.ind = "point", 
                            pointsize = NA,
                            mean.point = FALSE,
                            fill.ind = mdados$grupo,
                            addEllipses = TRUE,
                            ) +
  theme_classic() +
  geom_point(aes(shape = factor(mdados$grupo), 
                 fill = mdados$grupo, 
                 color = mdados$grupo), 
             size = 4) +
  scale_shape_manual(values = c(22, 24, 23), name = 'Grupo') +
  scale_fill_manual(values = c('deepskyblue', 'violetred', 'darkorange'), 
                    name = 'Grupo',
                    labels = c("AKI", "UC", "pFUS_UC")) +
  scale_color_manual(values = c('deepskyblue', 'violetred', 'darkorange'), 
                     name = 'Grupo',
                     labels = c("AKI", "UC", "pFUS_UC"))

print(PCAPLOT_TPM)
ggsave("PCA_TPM_GSE262787.png", width = 6, height = 4, dpi = 300)
cat("✅ PCA com TPM salvo: PCA_TPM_GSE262787.png\n")



# ==================== DENDROGRAMA / DENDROGRAM ====================

source("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/Scripts TCC/color_dend.R")
library(dendextend)

# Usar dados VST para dendrograma
color_dend(exp = assay(vsd), grupos = mdados$grupo)
cat("✅ Dendrograma gerado\n")

# ==================== FILTRAGEM DE AMOSTRAS ====================

mdados.filtered <- mdados %>% 
  dplyr::filter(grupo %in% c('AKI', 'pFUS_UC'))

counts.filtered <- counts[, rownames(mdados.filtered)]

# Verificar correspondência / Check matching
all(colnames(counts.filtered) == rownames(mdados.filtered))

tpm.filtered <- tpm[, rownames(mdados.filtered)]
tpm.filtered <- tpm.filtered %>%
  rownames_to_column('ENSEMBL') %>%
  dplyr::filter(ENSEMBL %in% res_pFUS$ENSEMBL) %>%
  left_join(., gene_anno, by = "ENSEMBL")

# ==================== PCA COM TPM FILTRADO ====================

# Executar PCA
pca <- PCA(t(tpm.filtered[,2:9]), graph = FALSE)

# Visualização PCA (mesmo estilo do GSE59958)
PCAPLOT_TPM <- fviz_pca_ind(pca, 
                            title = '',
                            geom.ind = "point", 
                            pointsize = NA,
                            mean.point = FALSE,
                            fill.ind = mdados.filtered$grupo,
                            addEllipses = TRUE) +  # ← remova a vírgula extra
  theme_classic() +
  geom_point(aes(shape = factor(mdados.filtered$grupo), 
                 fill = mdados.filtered$grupo, 
                 color = mdados.filtered$grupo), 
             size = 4) +
  scale_shape_manual(values = c(22, 24), name = 'Grupo') +
  scale_fill_manual(values = c('deepskyblue', 'violetred'), 
                    name = 'Grupo',
                    labels = c("AKI", "pFUS_UC")) +
  scale_color_manual(values = c('deepskyblue', 'violetred'), 
                     name = 'Grupo',
                     labels = c("AKI", "pFUS_UC"))

print(PCAPLOT_TPM)
ggsave("PCA_TPM_GSE262787_FILTERED.png", width = 6, height = 4, dpi = 300)
cat("✅ PCA com TPM filtrado salvo: PCA_TPM_GSE262787_FILTERED.png\n")

# ==================== DENDROGRAMA COM DADOS FILTRADOS ====================

# Para o dendrograma, usar a matriz numérica também
source("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/Scripts TCC/color_dend.R")
library(dendextend)

color_dend(exp=tpm.filtered[,2:9], grupos = mdados.filtered$grupo)

# Filtragem Definitiva 
counts.filtered <- as.data.frame(counts.filtered)
counts.definitive <- counts.filtered %>% dplyr::select(-GSM8178894, -GSM8178902)
mdados.definitive <- mdados.filtered[c(-4, -8), ]
tpm.definitive <- tpm.filtered %>% dplyr::select(-GSM8178894, -GSM8178902)

# PCA DEFINITIVO
pca <- PCA(t(tpm.definitive[,2:7]), graph = FALSE)

# Visualização PCA (mesmo estilo do GSE59958)
PCAPLOT_TPM <- fviz_pca_ind(pca, 
                            title = '',
                            geom.ind = "point",
                            mean.point = FALSE,
                            pointshape =21,
                            pointsize=4,
                            fill.ind = mdados.definitive$grupo,
                            addEllipses = TRUE,
                            repel=FALSE) +  # ← remova a vírgula extra
  theme_classic() + 
  scale_shape_manual(values = c(21, 21), name = 'Grupo', labels = c("AKI", "AKI+CTM's")) +
  scale_fill_manual(values = c('deepskyblue', 'violetred'), 
                    name = 'Grupo',
                    labels = c("AKI", "AKI+CTM's")) +
  scale_color_manual(values = c('deepskyblue', 'violetred'), 
                     name = 'Grupo',
                     labels = c("AKI", "AKI+CTM's"))

print(PCAPLOT_TPM)

# DENDOGRAMA DEFINITIVO
color_dend(exp=tpm.definitive[,2:7], grupos = mdados.definitive$grupo)

# ==================== HEATMAP / MAPA DE CALOR ====================

library(pheatmap)

# Preparar dados para heatmap
tpm.heatmap <- tpm.definitive[,2:7]

# Criar anotações
ann <- mdados.definitive %>%
  dplyr::select(grupo) %>%
  rename('Group' = grupo) %>%
  mutate(Group = case_when(
    Group == "AKI" ~ "AKI",
    Group == "pFUS_UC" ~ "AKI+MSC's"
  ))

# Gerar heatmap
pheatmap(
  tpm.heatmap,
  scale = 'row',
  show_rownames = FALSE,
  treeheight_row = 0,
  color = colorRampPalette(c('#175290', '#55a1fa', 'white', '#fe0131', 'darkred'))(100),
  annotation_col = ann,
  annotation_colors = list(
    Group = c(AKI = 'deepskyblue', "AKI+MSC's"= 'violetred')
  ),
  main = NA
)
cat("✅ Heatmap gerado\n")

# ==================== MATRIZ DE CORRELAÇÃO / CORRELATION MATRIX ====================

cor_matrix <- cor(tpm.definitive[,2:7], method = "pearson")

pheatmap(
  cor_matrix,
  main = NA,
  color = colorRampPalette(c("white", "#55a1fa", "#175290"))(100),
  display_numbers = FALSE,
  annotation_col = ann,
  annotation_row = ann,
  annotation_colors = list(
    Group = c(AKI = 'deepskyblue', "AKI+MSC's" = 'violetred')
  )
)
cat("✅ Matriz de correlação gerada\n")

# ==================== VOLCANO PLOT - UC vs AKI ====================

# Definir cores para diferentes categorias
keyvals_UC <- ifelse(
  res_UC$padj >= 0.05, "gray30",
  ifelse(
    res_UC$log2FoldChange <= -1, '#175290',
    ifelse(res_UC$log2FoldChange >= 1, '#fe0131', "gray30")
  )
)

keyvals_UC[is.na(keyvals_UC)] <- "gray30"

names(keyvals_UC)[keyvals_UC == '#175290'] <- "Infraexpressos"
names(keyvals_UC)[keyvals_UC == "gray30"] <- "Não significantes"
names(keyvals_UC)[keyvals_UC == '#fe0131'] <- "Supraexpressos"

EnhancedVolcano(
  res_UC,
  lab = " ",
  title = NULL,
  subtitle = NULL,
  caption = NULL,
  x = 'log2FoldChange',
  y = 'pvalue',
  pCutoffCol = 'padj',
  pCutoff = 0.05,
  FCcutoff = 1.25,
  colCustom = keyvals_UC
)
ggsave("Volcano_UC_vs_AKI_GSE262787.png", width = 10, height = 8, dpi = 300, bg = "white")
cat("✅ Volcano plot UC vs AKI: Volcano_UC_vs_AKI_GSE262787.png\n")

# ==================== VOLCANO PLOT - pFUS_UC vs AKI ====================

keyvals_pFUS <- ifelse(
  res_pFUS$padj >= 0.05, "gray30",
  ifelse(
    res_pFUS$log2FoldChange <= -1, '#175290',
    ifelse(res_pFUS$log2FoldChange >= 1, '#fe0131', "gray30")
  )
)

keyvals_pFUS[is.na(keyvals_pFUS)] <- "gray30"

names(keyvals_pFUS)[keyvals_pFUS == '#175290'] <- "Infraexpressos"
names(keyvals_pFUS)[keyvals_pFUS == "gray30"] <- "Não significantes"
names(keyvals_pFUS)[keyvals_pFUS == '#fe0131'] <- "Supraexpressos"

EnhancedVolcano(
  res_pFUS,
  lab = " ",
  title = NULL,
  subtitle = NULL,
  caption = NULL,
  x = 'log2FoldChange',
  y = 'pvalue',
  pCutoffCol = 'padj',
  pCutoff = 0.05,
  FCcutoff = 1.25,
  colCustom = keyvals_pFUS
)
ggsave("Volcano_pFUS_vs_AKI_GSE262787.png", width = 10, height = 8, dpi = 300, bg = "white")
cat("✅ Volcano plot pFUS_UC vs AKI: Volcano_pFUS_vs_AKI_GSE262787.png\n")

# ==================== ANÁLISE DESCRITIVA DE DEGs / DESCRIPTIVE ANALYSIS OF DEGs ====================

# UC vs AKI
degs_UC <- padjres_UC_1.25

count_degs_UC <- data.frame(
  Regulation = c("SUPRA", "INFRA"),
  Count = c(
    sum(degs_UC$log2FoldChange > 0, na.rm = TRUE),
    sum(degs_UC$log2FoldChange < 0, na.rm = TRUE)
  ),
  Color = c("#fe0131", "#175290")
)

print(count_degs_UC)

ggplot(count_degs_UC, aes(x = Regulation, y = Count, fill = Regulation)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = Count), vjust = 6, size = 8, fontface = "bold") +
  scale_fill_manual(values = c("SUPRA" = "#fe0131", "INFRA" = "#175290")) +
  labs(
    title = "UC vs AKI",
    x = "",
    y = "Número de Genes",
    fill = "Regulação"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11),
    legend.position = "none"
  )
ggsave("DEGs_Barplot_UC_vs_AKI_GSE262787.png", width = 5, height = 6, dpi = 300)

# pFUS_UC vs AKI
degs_pFUS <- padjres_pFUS_1.25

count_degs_pFUS <- data.frame(
  Regulation = c("SUPRA", "INFRA"),
  Count = c(
    sum(degs_pFUS$log2FoldChange > 0, na.rm = TRUE),
    sum(degs_pFUS$log2FoldChange < 0, na.rm = TRUE)
  ),
  Color = c("#fe0131", "#175290")
)

ggplot(count_degs_pFUS, aes(x = Regulation, y = Count, fill = Regulation)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = Count), vjust = 6, size = 8, fontface = "bold") +
  scale_fill_manual(values = c("SUPRA" = "#fe0131", "INFRA" = "#175290")) +
  labs(
    x = "",
    y = "Número de Genes",
    fill = "Regulação"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11),
    legend.position = "none"
  )
ggsave("DEGs_Barplot_pFUS_vs_AKI_GSE262787.png", width = 5, height = 6, dpi = 300)

# ==================== DESCOBERTA GENES DE INTERESSE ====================
# ==================== VOLCANO PLOT - ESCALA LINEAR COM DESTAQUE ====================
# ==================== VOLCANO PLOT - LINEAR SCALE WITH HIGHLIGHT ====================

# Português: Volcano plot com padj em escala linear normal, destacando genes com |LFC| > 7
#           Linha de corte visual: padj = 0.05 (forçando eixo Y para mostrar a linha)
# English: Volcano plot with padj in normal linear scale, highlighting genes with |LFC| > 7
#          Visual cutoff line: padj = 0.05 (forcing Y axis to show the line)

library(ggplot2)
library(ggrepel)
library(dplyr)

# Preparar dados
volcano_data <- padjres_pFUS_1.25  # ou res_UC

# Definir limites
lfc_superior <- 7
lfc_inferior <- -7
padj_corte <- 0.05

# Criar colunas
volcano_data <- volcano_data %>%
  mutate(
    log10_padj = -log10(padj),
    highlight = ifelse(
      (log2FoldChange > lfc_superior | log2FoldChange < lfc_inferior),
      SYMBOL,
      NA
    ),
    # Categoria para cor
    category = case_when(
      log2FoldChange > lfc_superior ~ "Supraexpresso (LFC > 7)",
      log2FoldChange < lfc_inferior ~ "Infraexpresso (LFC < -7)",
      TRUE ~ "Outros"
    )
  )

# Verificar o range do padj
max_padj <- max(volcano_data$padj, na.rm = TRUE)
cat("📊 RANGE DO PADJ:\n")
cat("Mínimo:", min(volcano_data$padj, na.rm = TRUE), "\n")
cat("Máximo:", max_padj, "\n")
cat("Mediana:", median(volcano_data$padj, na.rm = TRUE), "\n\n")

# Definir limite superior do eixo Y (pelo menos 0.1 para mostrar a linha de 0.05)
y_max <- max(max_padj * 1.2, 0.1)  # 20% acima do máximo ou pelo menos 0.1

cat("📊 CONFIGURAÇÃO DO EIXO Y:\n")
cat("Limite superior definido:", round(y_max, 6), "\n")
cat("Linha de corte (0.05) está dentro do intervalo:", padj_corte <= y_max, "\n\n")

# Contar genes por categoria
cat("\n📊 CONTAGEM DE GENES:\n")
print(table(volcano_data$category))

# Mostrar genes destacados
highlighted_genes <- volcano_data %>%
  dplyr::filter(!is.na(highlight)) %>%
  dplyr::select(SYMBOL, log2FoldChange, padj, log10_padj) %>%
  arrange(desc(abs(log2FoldChange)))

cat("\n🏆 GENES COM |LFC| > 7:\n")
if(nrow(highlighted_genes) > 0) {
  print(highlighted_genes)
} else {
  cat("Nenhum gene encontrado com |LFC| > 7.\n")
}

# ==================== VOLCANO PLOT ====================

p_linear <- ggplot(volcano_data, aes(x = log2FoldChange, y = padj)) +
  
  # Linhas de referência para LFC
  geom_vline(xintercept = c(lfc_inferior, lfc_superior), 
             linetype = "dashed", color = "gray30", alpha = 0.8, size = 1) +
  
  # Linha de corte para padj (sempre adicionada, pois forçamos o eixo Y)
  geom_hline(yintercept = padj_corte, 
             linetype = "dashed", color = "purple", alpha = 0.8, size = 1) +
  
  # Pontos
  geom_point(aes(color = category), size = 2.5, alpha = 0.8) +
  
  # Destacar genes com contorno preto
  geom_point(data = subset(volcano_data, !is.na(highlight)),
             aes(x = log2FoldChange, y = padj),
             size = 5, shape = 21, fill = NA, color = "black", stroke = 1.5) +
  
  # Labels dos genes destacados
  geom_text_repel(data = subset(volcano_data, !is.na(highlight)),
                  aes(label = highlight),
                  size = 4.2,
                  box.padding = 0.8,
                  point.padding = 0.6,
                  force = 5,
                  max.overlaps = 30,
                  segment.color = "black",
                  segment.size = 0.6,
                  fontface = "bold",
                  bg.color = "white",
                  bg.r = 0.15) +
  
  # Cores
  scale_color_manual(
    values = c(
      "Supraexpresso (LFC > 7)" = "#fe0131",
      "Infraexpresso (LFC < -7)" = "#175290",
      "Outros" = "#F0F0F0"
    )
  ) +
  
  # Labels
  labs(
    title = "Volcano Plot - pFUS_UC vs AKI",
    subtitle = paste0("Destaque: genes com |log2FoldChange| > 7 | Linha roxa: padj = 0.05"),
    x = expression(Log[2]~Fold~Change),
    y = "P-ajustado (padj)",
    color = "Categoria",
    caption = paste0(
      "Genes destacados: ", sum(!is.na(volcano_data$highlight)), "\n",
      "Nota: Eixo Y estendido para ", round(y_max, 6), " para visualizar a linha de corte (0.05)"
    )
  ) +
  
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 11, face = "bold"),
    plot.caption = element_text(size = 9, color = "gray40", hjust = 0)
  ) +
  
  # Ajustar eixos - FORÇANDO Y_MAX PARA INCLUIR A LINHA DE CORTE
  scale_x_continuous(
    breaks = seq(floor(min(volcano_data$log2FoldChange, na.rm = TRUE)), 
                 ceiling(max(volcano_data$log2FoldChange, na.rm = TRUE)), 
                 by = 2),
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  scale_y_continuous(
    breaks = c(0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.15, 0.2),
    expand = expansion(mult = c(0.02, 0.05)),
    limits = c(0, y_max)  # FORÇANDO O LIMITE SUPERIOR
  )

# Exibir e salvar
print(p_linear)
ggsave("Volcano_Linear_LFC7_Destaque_pFUS_vs_AKI.png", 
       plot = p_linear, 
       width = 12, 
       height = 7, 
       dpi = 300, 
       bg = "white")
cat("✅ Volcano plot salvo: Volcano_Linear_LFC7_Destaque_pFUS_vs_AKI.png\n")

# ==================== SALVAR TABELA ====================

if(nrow(highlighted_genes) > 0) {
  highlighted_genes_export <- highlighted_genes %>%
    mutate(
      `-log10(padj)` = round(log10_padj, 2),
      `P-valor` = format(padj, scientific = TRUE, digits = 3),
      `Significativo (padj < 0.05)` = ifelse(padj < 0.05, "Sim", "Não")
    ) %>%
    dplyr::select(SYMBOL, log2FoldChange, `P-valor`, `-log10(padj)`, padj, `Significativo (padj < 0.05)`)
  
  write.csv(highlighted_genes_export, "Genes_Destacados_LFC7_GSE262787.csv", row.names = FALSE)
  cat("✅ Tabela salva: Genes_Destacados_LFC7_GSE262787.csv\n")
  
  # Mostrar quais genes estão acima da linha (não significativos)
  cat("\n📋 GENES COM |LFC| > 7 E padj > 0.05:\n")
  genes_acima <- highlighted_genes_export %>% dplyr::filter(padj > 0.05)
  if(nrow(genes_acima) > 0) {
    print(genes_acima[, c("SYMBOL", "log2FoldChange", "padj")])
  } else {
    cat("Nenhum gene com |LFC| > 7 e padj > 0.05.\n")
    cat("Todos os genes com |LFC| > 7 são estatisticamente significativos (padj < 0.05)!\n")
  }
}

# ==================== RESUMO ====================
cat("\n" + strrep("=", 60) + "\n")
cat("📊 RESUMO\n")
cat(strrep("=", 60) + "\n")
cat("Critério de destaque:\n")
cat("  • |log2FoldChange| > 7\n\n")
cat("Configuração do eixo Y:\n")
cat("  • Máximo dos dados:", max_padj, "\n")
cat("  • Limite forçado:", round(y_max, 6), "\n")
cat("  • Linha de corte (0.05) está dentro do intervalo\n\n")
cat("Genes destacados:", nrow(highlighted_genes), "\n")
cat("  • Com padj > 0.05:", sum(highlighted_genes$padj > 0.05, na.rm = TRUE), "\n")
cat("  • Com padj < 0.05:", sum(highlighted_genes$padj < 0.05, na.rm = TRUE), "\n")
cat(strrep("=", 60) + "\n")

# ==================== CÁLCULO Z-SCORE ====================

carregar_vst_definitivo <- function(caminho, nome) {
  dados <- read.csv(caminho, stringsAsFactors = FALSE, check.names = FALSE)
  symbols <- dados[[2]]
  
  validos <- !is.na(symbols) & 
    symbols != "" & 
    trimws(symbols) != "" & 
    !duplicated(symbols)
  
  dados <- dados[validos, ]
  symbols <- symbols[validos]
  
  col_amostras <- 3:(ncol(dados)-1)
  dados_amostras <- dados[, col_amostras, drop = FALSE]
  
  dados_numericos <- as.data.frame(lapply(dados_amostras, as.numeric))
  rownames(dados_numericos) <- symbols
  
  cat("✅", nome, "-", nrow(dados_numericos), "genes\n")
  return(dados_numericos)
}

vst_gse <- carregar_vst_definitivo("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE6/GSE262787_Expressao_Transformada_VST.csv", "GSE262787")

zscore_por_gene <- function(expr_df) {
  expr_matrix <- as.matrix(expr_df)
  gene_means <- rowMeans(expr_matrix, na.rm = TRUE)
  gene_sd <- apply(expr_matrix, 1, sd, na.rm = TRUE)
  gene_sd[gene_sd == 0] <- 1
  z_matrix <- (expr_matrix - gene_means) / gene_sd
  return(as.data.frame(z_matrix))
}

z_gene_gse <- zscore_por_gene(vst_gse)
cat("✅ Z-score calculado\n")

# ==================== GENES SELECIONADOS A PARTIR DO VOLCANO PLOT ====================

# Genes destacados no volcano plot (|LFC| > 7)
# SUPRAEXPRESSOS (LFC > 7): Rps3a2, Il11ra2, Rps3a3
# INFRAEXPRESSOS (LFC < -7): Zfp968, Rps12l1, Exosc6, Htd2, Lenep

genes_supra <- c("Rps3a2", "Il11ra2", "Rps3a3")
genes_infra <- c("Zfp968", "Rps12l1", "Exosc6", "Htd2", "Lenep")
genes_selecionados <- c(genes_supra, genes_infra)

# Verificar quais genes existem nos dados
genes_supra_presentes <- genes_supra[genes_supra %in% res_UC$SYMBOL]
genes_infra_presentes <- genes_infra[genes_infra %in% res_UC$SYMBOL]
genes_presentes <- c(genes_supra_presentes, genes_infra_presentes)

cat("\n" + strrep("=", 60) + "\n")
cat("📊 GENES SELECIONADOS PARA ANÁLISE\n")
cat(strrep("=", 60) + "\n")
cat("Genes SUPRA (LFC > 7) encontrados:", paste(genes_supra_presentes, collapse = ", "), "\n")
cat("Genes INFRA (LFC < -7) encontrados:", paste(genes_infra_presentes, collapse = ", "), "\n")
cat("Total:", length(genes_presentes), "genes\n")

if (length(genes_presentes) == 0) {
  cat("⚠️ Nenhum gene selecionado encontrado. Usando top 10 DEGs...\n")
  genes_presentes <- res_UC %>%
    filter(!is.na(SYMBOL)) %>%
    arrange(desc(abs(log2FoldChange))) %>%
    slice_head(n = 10) %>%
    pull(SYMBOL)
  cat("Top 10 DEGs:", paste(genes_presentes, collapse = ", "), "\n")
}

# ==================== GRÁFICO Z-SCORE COM LINHAS ====================
# (Apenas pFUS_UC vs AKI - removendo UC)

criar_grafico_zscore_com_grupos <- function(zscore_df, dataset_nome, grupos_amostras) {
  
  # Filtrar apenas genes presentes
  genes_plot <- genes_presentes[genes_presentes %in% rownames(zscore_df)]
  
  if (length(genes_plot) == 0) {
    cat("❌ Nenhum gene encontrado em", dataset_nome, "\n")
    return(NULL)
  }
  
  cat("✅", dataset_nome, "- Plotando genes:", paste(genes_plot, collapse = ", "), "\n")
  
  dados_plot <- zscore_df[genes_plot, , drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("Gene") %>%
    pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
    mutate(
      Gene = factor(Gene, levels = genes_plot)
    )
  
  amostras_ordenadas <- colnames(zscore_df)
  mapa_grupos <- data.frame(
    Amostra = amostras_ordenadas,
    Grupo = grupos_amostras
  )
  
  dados_plot <- dados_plot %>%
    left_join(mapa_grupos, by = "Amostra") %>%
    # Filtrar apenas AKI e pFUS_UC (remover UC)
    dplyr::filter(Grupo %in% c("AKI", "pFUS_UC"))
  
  p <- ggplot(dados_plot, aes(x = Gene, y = Zscore, color = Grupo, group = Amostra)) +
    geom_line(alpha = 0.5, linewidth = 0.6) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray30", linewidth = 0.8) +
    labs(
      title = paste("Z-score -", dataset_nome, "(AKI vs pFUS_UC)"),
      subtitle = paste(length(genes_plot), "genes |", ncol(zscore_df), "amostras"),
      x = "Gene",
      y = "Z-score",
      color = "Grupo"
    ) +
    scale_color_manual(
      values = c("AKI" = "deepskyblue", "pFUS_UC" = "darkorange"),
      labels = c("AKI" = "AKI", "pFUS_UC" = "pFUS_UC")
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray40"),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
      axis.text.y = element_text(size = 10),
      legend.position = "top",
      legend.title = element_text(face = "bold")
    )
  
  return(p)
}

# Definir grupos para GSE262787
grupos_gse <- mdados.definitive$grupo

# Gerar gráfico Z-score
grafico_gse <- criar_grafico_zscore_com_grupos(z_gene_gse, "GSE262787", grupos_gse)
if (!is.null(grafico_gse)) {
  print(grafico_gse)
  ggsave("Zscore_Lineplot_GSE262787_GenesDestacados.png", grafico_gse, width = 12, height = 7, dpi = 300)
  cat("✅ Z-score lineplot salvo: Zscore_Lineplot_GSE262787_GenesDestacados.png\n")
}

# ==================== SCATTERPLOT Z-SCORE POR GENE ====================

# Preparar dados longos para scatterplot
z_gene_df <- rownames_to_column(z_gene_gse, "Gene")

amostras_cols <- colnames(z_gene_df)[-1]

z_gene_long <- z_gene_df %>%
  pivot_longer(
    cols = all_of(amostras_cols),
    names_to = "Amostra",
    values_to = "Zscore"
  )

grupos_df <- data.frame(
  Amostra = amostras_cols,
  Grupo = grupos_gse
)

z_gene_long <- z_gene_long %>%
  left_join(grupos_df, by = "Amostra") %>%
  # Filtrar apenas AKI e pFUS_UC (remover UC)
  dplyr::filter(Grupo %in% c("AKI", "pFUS_UC"))

# Preparar dados para scatterplot
dados_scatter_separado <- z_gene_long %>%
  dplyr::filter(Gene %in% genes_presentes) %>%
  mutate(
    Gene_num = as.numeric(factor(Gene, levels = genes_presentes)),
    Posicao_X = case_when(
      Grupo == "AKI" ~ Gene_num - 0.2,
      Grupo == "pFUS_UC" ~ Gene_num + 0.2,
      TRUE ~ Gene_num
    ),
    Gene_Posicao = factor(Gene, levels = genes_presentes)
  )

cat("\n📊 GRUPOS PRESENTES NO SCATTERPLOT:\n")
print(table(dados_scatter_separado$Grupo))

# Criar scatterplot
scatterplot_separado <- ggplot(dados_scatter_separado, 
                               aes(x = Posicao_X, y = Zscore, 
                                   color = Grupo, shape = Grupo)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
  geom_jitter(width = 0.05, height = 0, size = 3, alpha = 0.8) +
  
  geom_vline(
    xintercept = 1:length(genes_presentes) + 0.5,
    linetype = "dotted", 
    color = "gray80", 
    alpha = 0.7
  ) +
  
  scale_color_manual(
    values = c("AKI" = "deepskyblue", "pFUS_UC" = "darkorange"),
    labels = c("AKI" = "AKI", "pFUS_UC" = "pFUS_UC")
  ) +
  
  scale_shape_manual(
    values = c("AKI" = 16, "pFUS_UC" = 17),
    labels = c("AKI" = "AKI", "pFUS_UC" = "pFUS_UC")
  ) +
  
  scale_x_continuous(
    breaks = 1:length(genes_presentes),
    labels = genes_presentes,
    name = NULL,
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  
  labs(
    title = "Z-score por Gene - AKI vs pFUS_UC",
    subtitle = paste0("GSE262787 | Genes com |LFC| > 7 | Pontos deslocados horizontalmente por grupo"),
    y = "Z-score",
    color = "Grupo",
    shape = "Grupo",
    caption = "Linha tracejada: Z=0 | Linhas verticais: separação entre genes"
  ) +
  
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, size = 10, face = "bold"),
    axis.text.y = element_text(size = 10),
    axis.title.y = element_text(size = 11, face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 9),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30"),
    plot.caption = element_text(size = 8, color = "gray50", hjust = 0),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank()
  )

print(scatterplot_separado)
ggsave("Zscore_Scatterplot_GSE262787_GenesDestacados.png", 
       plot = scatterplot_separado, 
       width = 14, 
       height = 7, 
       dpi = 300, 
       bg = "white")
cat("✅ Scatterplot salvo: Zscore_Scatterplot_GSE262787_GenesDestacados.png\n")

# ==================== ANÁLISE DE DIFERENÇAS ENTRE GENES ====================
# SUPRA (primeiros 3) vs INFRA (últimos 5)

cat("\n" + strrep("=", 60) + "\n")
cat("📊 ANÁLISE DE DIFERENÇAS ENTRE GENES SUPRA E INFRA\n")
cat(strrep("=", 60) + "\n")

# Verificar genes presentes para análise de diferenças
genes_supra_presentes <- genes_supra[genes_supra %in% unique(z_gene_long$Gene)]
genes_infra_presentes <- genes_infra[genes_infra %in% unique(z_gene_long$Gene)]

cat("Genes SUPRA disponíveis:", paste(genes_supra_presentes, collapse = ", "), "\n")
cat("Genes INFRA disponíveis:", paste(genes_infra_presentes, collapse = ", "), "\n")
cat("Total combinações:", length(genes_supra_presentes) * length(genes_infra_presentes), "\n")

# Função para calcular diferenças
calcular_diferenca_genes <- function(dados_long, gene1, gene2) {
  dados_filtrados <- dados_long %>%
    dplyr::filter(Gene %in% c(gene1, gene2))
  
  if (length(unique(dados_filtrados$Gene)) < 2) {
    warning(paste("Genes não encontrados:", gene1, gene2))
    return(NULL)
  }
  
  dados_wide <- dados_filtrados %>%
    dplyr::select(Amostra, Gene, Zscore, Grupo) %>%
    pivot_wider(names_from = Gene, values_from = Zscore) %>%
    mutate(Diferenca = !!sym(gene1) - !!sym(gene2)) %>%
    dplyr::select(Amostra, Grupo, Diferenca, !!sym(gene1), !!sym(gene2))
  
  names(dados_wide)[3] <- paste0("Diferenca_", gene1, "_", gene2)
  return(dados_wide)
}

# Função para plotar diferenças
plot_diferenca <- function(dados, gene1, gene2, titulo) {
  if (is.null(dados) || nrow(dados) == 0) return(NULL)
  
  nome_diferenca <- paste0("Diferenca_", gene1, "_", gene2)
  if (!nome_diferenca %in% names(dados)) return(NULL)
  
  dados$Diferenca_plot <- dados[[nome_diferenca]]
  
  ggplot(dados, aes(x = Grupo, y = Diferenca_plot, color = Grupo, shape = Grupo)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
    geom_jitter(width = 0.15, height = 0, size = 4, alpha = 0.8) +
    scale_color_manual(
      values = c("AKI" = "deepskyblue", "pFUS_UC" = "darkorange"),
      labels = c("AKI" = "AKI", "pFUS_UC" = "pFUS_UC")
    ) +
    scale_shape_manual(
      values = c("AKI" = 16, "pFUS_UC" = 17),
      labels = c("AKI" = "AKI", "pFUS_UC" = "pFUS_UC")
    ) +
    labs(
      y = paste0(gene1, " - ", gene2, " (Z-score)"),
      x = "Grupo",
      title = titulo,
      subtitle = paste0("Valores positivos = ", gene1, " > ", gene2,
                        " | Valores negativos = ", gene1, " < ", gene2),
      color = "Grupo",
      shape = "Grupo"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
      plot.subtitle = element_text(hjust = 0.5, size = 9, color = "gray30"),
      legend.position = "right"
    )
}

# ==================== CALCULAR TODAS AS COMBINAÇÕES SUPRA vs INFRA ====================

plot_list <- list()
plot_index <- 1

for (gene_supra in genes_supra_presentes) {
  for (gene_infra in genes_infra_presentes) {
    
    cat("Calculando:", gene_supra, "-", gene_infra, "\n")
    
    diff_result <- calcular_diferenca_genes(z_gene_long, gene_supra, gene_infra)
    
    if (!is.null(diff_result)) {
      p <- plot_diferenca(
        diff_result, 
        gene_supra, 
        gene_infra, 
        paste0("Supra - Infra: ", gene_supra, " - ", gene_infra)
      )
      
      if (!is.null(p)) {
        nome_arquivo <- paste0("Diferenca_Supra_", gene_supra, "_Infra_", gene_infra, "_GSE262787.png")
        ggsave(nome_arquivo, p, width = 8, height = 6, dpi = 300)
        plot_list[[plot_index]] <- p
        plot_index <- plot_index + 1
        print(p)
      }
    }
  }
}

cat("\n✅", length(plot_list), "gráficos de diferenças gerados!\n")

# ==================== GRÁFICOS COMBINADOS ====================

if (length(plot_list) >= 2) {
  library(patchwork)
  
  # Organizar em grid (máximo 2x2 por página)
  n_plots <- length(plot_list)
  n_cols <- 3
  n_rows <- ceiling(n_plots / n_cols)
  
  # Criar grid com patchwork
  grafico_grid <- wrap_plots(plot_list, ncol = n_cols)
  
  grafico_combinado <- grafico_grid +
    plot_annotation(
      title = "Diferenças de Expressão: Genes SUPRA vs INFRA",
      subtitle = "GSE262787 - AKI vs pFUS_UC | SUPRA (LFC > 7) - INFRA (LFC < -7)",
      theme = theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5, size = 12)
      )
    )
  
  print(grafico_combinado)
  ggsave("Diferencas_Supra_Infra_Combinado_GSE262787.png", 
         grafico_combinado, 
         width = 14, 
         height = 10, 
         dpi = 300)
  cat("✅ Gráfico combinado salvo: Diferencas_Supra_Infra_Combinado_GSE262787.png\n")
}

# ==================== TABELA RESUMO DAS DIFERENÇAS ====================

# Calcular estatísticas das diferenças para cada combinação
resumo_diffs <- data.frame()

for (gene_supra in genes_supra_presentes) {
  for (gene_infra in genes_infra_presentes) {
    
    nome_coluna <- paste0("Diferenca_", gene_supra, "_", gene_infra)
    
    # Tentar obter os dados de diferença
    diff_data <- calcular_diferenca_genes(z_gene_long, gene_supra, gene_infra)
    
    if (!is.null(diff_data) && nome_coluna %in% names(diff_data)) {
      
      # Calcular estatísticas para AKI
      aki_vals <- diff_data[[nome_coluna]][diff_data$Grupo == "AKI"]
      # Calcular estatísticas para pFUS_UC
      pfus_vals <- diff_data[[nome_coluna]][diff_data$Grupo == "pFUS_UC"]
      
      if (length(aki_vals) > 0 && length(pfus_vals) > 0) {
        teste_wilcox <- wilcox.test(aki_vals, pfus_vals)
        
        resumo_diffs <- rbind(resumo_diffs, data.frame(
          Comparacao = paste0(gene_supra, " - ", gene_infra),
          Media_AKI = mean(aki_vals, na.rm = TRUE),
          Media_pFUS_UC = mean(pfus_vals, na.rm = TRUE),
          Diferenca_medias = mean(pfus_vals, na.rm = TRUE) - mean(aki_vals, na.rm = TRUE),
          p_valor_wilcoxon = teste_wilcox$p.value
        ))
      }
    }
  }
}

if (nrow(resumo_diffs) > 0) {
  cat("\n📊 RESUMO ESTATÍSTICO DAS DIFERENÇAS:\n")
  print(resumo_diffs)
  write.csv(resumo_diffs, "Resumo_Diferencas_Supra_Infra_GSE262787.csv", row.names = FALSE)
  cat("✅ Tabela resumo salva: Resumo_Diferencas_Supra_Infra_GSE262787.csv\n")
}

# ==================== RESUMO DIFERENÇAS ====================
cat("\n" + strrep("=", 60) + "\n")
cat("📊 ANÁLISE COMPLETA - GENES COM |LFC| > 7\n")
cat(strrep("=", 60) + "\n")
cat("SUPRA (LFC > 7):", paste(genes_supra_presentes, collapse = ", "), "\n")
cat("INFRA (LFC < -7):", paste(genes_infra_presentes, collapse = ", "), "\n")
cat("Total de genes:", length(genes_presentes), "\n")
cat("Total de combinações SUPRA vs INFRA:", length(plot_list), "\n\n")
cat("Arquivos gerados:\n")
cat("  • Zscore_Lineplot_GSE262787_GenesDestacados.png\n")
cat("  • Zscore_Scatterplot_GSE262787_GenesDestacados.png\n")
cat("  • Diferencas_Supra_Infra_Combinado_GSE262787.png\n")
cat("  • Resumo_Diferencas_Supra_Infra_GSE262787.csv\n")
cat("  • Gráficos individuais: Diferenca_Supra_*_Infra_*.png\n")
cat(strrep("=", 60) + "\n")

# ==================== RESUMO FINAL / FINAL SUMMARY ====================

cat("\n" + strrep("=", 60) + "\n")
cat("RESUMO DA ANÁLISE DO ESTUDO GSE262787\n")
cat("ANALYSIS SUMMARY FOR STUDY GSE262787\n")
cat(strrep("=", 60) + "\n\n")

cat("📊 ESTATÍSTICAS GERAIS / GENERAL STATISTICS:\n")
cat(strrep("-", 40) + "\n")
cat("Total de genes analisados:", nrow(res_UC), "\n")
cat("Genes com anotação completa:", nrow(res_UC), "\n\n")

cat("🎯 GENES DIFERENCIALMENTE EXPRESSOS (LFC > 1.25, padj < 0.05):\n")
cat(strrep("-", 40) + "\n")
cat("UC vs AKI - Total DEGs:", nrow(padjres_UC_1.25), "\n")
cat("  • Supraexpressos:", sum(padjres_UC_1.25$log2FoldChange > 0), "\n")
cat("  • Infraexpressos:", sum(padjres_UC_1.25$log2FoldChange < 0), "\n\n")
cat("pFUS_UC vs AKI - Total DEGs:", nrow(padjres_pFUS_1.25), "\n")
cat("  • Supraexpressos:", sum(padjres_pFUS_1.25$log2FoldChange > 0), "\n")
cat("  • Infraexpressos:", sum(padjres_pFUS_1.25$log2FoldChange < 0), "\n\n")

cat("💾 ARQUIVOS GERADOS / FILES GENERATED:\n")
cat(strrep("-", 40) + "\n")
cat("1. GSE262787_Expressao_Transformada_VST.csv - Expressão transformada\n")
cat("2. GSE262787_DEG_UC_LFC1.25.csv - DEGs UC vs AKI\n")
cat("3. GSE262787_DEG_pFUS_LFC1.25.csv - DEGs pFUS_UC vs AKI\n")
cat("4. PCA_GSE262787.png - Análise de componentes principais\n")
cat("5. Volcano_UC_vs_AKI_GSE262787.png - Volcano plot UC vs AKI\n")
cat("6. Volcano_pFUS_vs_AKI_GSE262787.png - Volcano plot pFUS_UC vs AKI\n")
cat("7. Zscore_Lineplot_GSE262787.png - Z-score por gene (linhas)\n")
cat("8. Zscore_Scatterplot_GSE262787.png - Z-score por gene (scatter)\n")
cat("9. Diferencas_Genes_Combinado_GSE262787.png - Análise de diferenças\n\n")

cat("✅ ANÁLISE CONCLUÍDA COM SUCESSO!\n")
cat("✅ ANALYSIS COMPLETED SUCCESSFULLY!\n")
cat(strrep("=", 60) + "\n")

# ==================== ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA - GSE262787 ====================
# ==================== SIGNATURE CLASSIFICATION ANALYSIS - GSE262787 ====================

# Português: Avaliar se a diferença entre genes consegue classificar corretamente
#           AKI (doente) vs pFUS_UC (saudável/regenerado)
# English: Assess whether gene differences correctly classify AKI (diseased) vs pFUS_UC (healthy/regenerated)

# Genes da assinatura (SUPRA e INFRA conforme identificado no volcano plot)
# SUPRA (LFC > 7): Rps3a2, Il11ra2, Rps3a3
# INFRA (LFC < -7): Zfp968, Rps12l1, Exosc6, Htd2, Lenep

genes_supra <- c("Rps3a2", "Il11ra2", "Rps3a3")
genes_infra <- c("Zfp968", "Rps12l1", "Exosc6", "Htd2", "Lenep")
genes_selecionados <- c(genes_supra, genes_infra)

# Verificar genes presentes
genes_supra_presentes <- genes_supra[genes_supra %in% unique(z_gene_long$Gene)]
genes_infra_presentes <- genes_infra[genes_infra %in% unique(z_gene_long$Gene)]
genes_presentes <- c(genes_supra_presentes, genes_infra_presentes)

cat("\n" + strrep("=", 70) + "\n")
cat("📊 ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA MOLECULAR\n")
cat(strrep("=", 70) + "\n")
cat("Genes SUPRA (LFC > 7):", paste(genes_supra_presentes, collapse = ", "), "\n")
cat("Genes INFRA (LFC < -7):", paste(genes_infra_presentes, collapse = ", "), "\n")
cat("Classificação: AKI = Doente (Negativo) | pFUS_UC = Saudável (Positivo)\n")
cat("Cutoff: Z-score < 0 = Saudável | Z-score > 0 = Doente\n\n")

# Verificar grupos presentes
grupos_unicos <- unique(z_gene_long$Grupo)
cat("Grupos encontrados nos dados:", paste(grupos_unicos, collapse = ", "), "\n")

# Definir grupos
doente_grupo <- "AKI"
saudavel_grupo <- "pFUS_UC"

# Verificar se temos genes suficientes
if(length(genes_supra_presentes) < 1 || length(genes_infra_presentes) < 1) {
  
  cat("❌ Genes insuficientes para análise. Necessário pelo menos 1 SUPRA e 1 INFRA.\n")
  cat("❌ Insufficient genes for analysis. Need at least 1 SUPRA and 1 INFRA.\n")
  
} else {
  
  # Calcular todas as combinações SUPRA vs INFRA e classificação
  resultados_classificacao <- data.frame()
  
  for(gene_supra in genes_supra_presentes) {
    for(gene_infra in genes_infra_presentes) {
      
      # Calcular diferença
      diff_data <- z_gene_long %>%
        dplyr::filter(Gene %in% c(gene_supra, gene_infra)) %>%
        dplyr::select(Amostra, Gene, Zscore, Grupo) %>%
        pivot_wider(names_from = Gene, values_from = Zscore) %>%
        mutate(
          Diferenca = !!sym(gene_supra) - !!sym(gene_infra),
          # Classificação pela assinatura: Z-score < 0 = Saudável, Z-score > 0 = Doente
          Classificado = ifelse(Diferenca < 0, "Saudável", "Doente"),
          # Real
          Real = ifelse(Grupo == saudavel_grupo, "Saudável", "Doente")
        )
      
      # Adicionar à tabela
      resultados_classificacao <- rbind(resultados_classificacao, data.frame(
        Assinatura = paste0(gene_supra, " - ", gene_infra),
        Amostra = diff_data$Amostra,
        Real = diff_data$Real,
        Classificado = diff_data$Classificado,
        Diferenca = diff_data$Diferenca
      ))
    }
  }
}
  # ==================== CALCULAR FDR PARA CADA ASSINATURA ====================
  
  cat("\n📊 FDR POR ASSINATURA:\n")
  cat(strrep("-", 70), "\n")
  
  resultados_fdr <- data.frame()
  
  for(ass in unique(resultados_classificacao$Assinatura)) {
    
    dados_ass <- resultados_classificacao %>% dplyr::filter(Assinatura == ass)
    
    # Matriz de confusão
    tp <- sum(dados_ass$Real == "Saudável" & dados_ass$Classificado == "Saudável")
    fp <- sum(dados_ass$Real == "Doente" & dados_ass$Classificado == "Saudável")
    tn <- sum(dados_ass$Real == "Doente" & dados_ass$Classificado == "Doente")
    fn <- sum(dados_ass$Real == "Saudável" & dados_ass$Classificado == "Doente")
    
    total_positivos_classificados <- tp + fp
    total_negativos_classificados <- tn + fn
    
    fdr <- ifelse(total_positivos_classificados > 0, fp / total_positivos_classificados, NA)
    for_rate <- ifelse(total_negativos_classificados > 0, fn / total_negativos_classificados, NA)
    acuracia <- (tp + tn) / (tp + tn + fp + fn)
    
    # Armazenar resultados
    resultados_fdr <- rbind(resultados_fdr, data.frame(
      Assinatura = ass,
      TP = tp,
      FP = fp,
      TN = tn,
      FN = fn,
      FDR = fdr,
      FOR = for_rate,
      Acurácia = acuracia
    ))
    
    cat("\n🔹", ass, "\n")
    cat("   Matriz de Confusão:\n")
    cat("                  Real\n")
    cat("                  Doente  Saudável\n")
    cat("   Classificado   -----------------\n")
    cat("   Doente         ", sprintf("%3d", tn), "    ", sprintf("%3d", fn), "\n")
    cat("   Saudável       ", sprintf("%3d", fp), "    ", sprintf("%3d", tp), "\n\n")
    
    cat("   TP (Verdadeiros Positivos):", tp, "\n")
    cat("   FP (Falsos Positivos):", fp, "\n")
    cat("   TN (Verdadeiros Negativos):", tn, "\n")
    cat("   FN (Falsos Negativos):", fn, "\n\n")
    
    cat("   📈 FDR (False Discovery Rate):", sprintf("%.1f%%", fdr * 100), "\n")
    cat("      → Dos classificados como SAUDÁVEIS,", sprintf("%.1f%%", fdr * 100), "são na verdade DOENTES\n\n")
    
    cat("   📉 FOR (False Omission Rate):", sprintf("%.1f%%", for_rate * 100), "\n")
    cat("      → Dos classificados como DOENTES,", sprintf("%.1f%%", for_rate * 100), "são na verdade SAUDÁVEIS\n\n")
    
    cat("   ✅ Acurácia:", sprintf("%.1f%%", acuracia * 100), "\n")
  }
  
  # ==================== ANÁLISE DE DIFERENÇAS E RANKING DE ASSINATURAS ====================
  # ==================== DIFFERENCE ANALYSIS AND SIGNATURE RANKING ====================
  
  # Português: Calcular teste t e variância para rankear as melhores assinaturas
  # English: Calculate t-test and variance to rank the best signatures
  
  cat("\n" + strrep("=", 80) + "\n")
  cat("📊 ANÁLISE DE DIFERENÇAS E RANKING DE ASSINATURAS\n")
  cat(strrep("=", 80) + "\n\n")
  
  # ==================== CALCULAR MÉTRICAS PARA CADA ASSINATURA ====================
  
  resultados_ranking <- data.frame()
  
  for (gene_supra in genes_supra_presentes) {
    for (gene_infra in genes_infra_presentes) {
      
      # Calcular diferença
      diff_data <- z_gene_long %>%
        dplyr::filter(Gene %in% c(gene_supra, gene_infra)) %>%
        dplyr::select(Amostra, Gene, Zscore, Grupo) %>%
        pivot_wider(names_from = Gene, values_from = Zscore) %>%
        mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
      
      # Separar grupos
      doente_vals <- diff_data$Diferenca[diff_data$Grupo == doente_grupo]
      saudavel_vals <- diff_data$Diferenca[diff_data$Grupo == saudavel_grupo]
      
      if(length(doente_vals) >= 2 && length(saudavel_vals) >= 2) {
        
        # ========== TESTE T ==========
        t_test <- t.test(doente_vals, saudavel_vals, var.equal = FALSE)
        
        # ========== ESTATÍSTICAS DESCRITIVAS ==========
        media_doente <- mean(doente_vals, na.rm = TRUE)
        media_saudavel <- mean(saudavel_vals, na.rm = TRUE)
        var_doente <- var(doente_vals, na.rm = TRUE)
        var_saudavel <- var(saudavel_vals, na.rm = TRUE)
        
        # ========== MÉTRICAS DE DISCRIMINAÇÃO ==========
        # Diferença absoluta das médias
        diff_medias <- abs(media_saudavel - media_doente)
        
        # T-statistic (valor absoluto)
        t_stat <- abs(t_test$statistic)
        
        # P-valor
        p_valor <- t_test$p.value
        
        # Cohen's d (tamanho do efeito)
        pooled_sd <- sqrt((var_doente + var_saudavel) / 2)
        cohens_d <- diff_medias / pooled_sd
        
        # Razão de variâncias (F)
        var_ratio <- max(var_doente, var_saudavel) / min(var_doente, var_saudavel)
        
        # Índice de sobreposição (quanto menor, melhor)
        overlap_index <- 2 * pnorm(-abs(media_saudavel - media_doente) / 
                                     sqrt((var_doente + var_saudavel) / 2))
        
        # ========== ARMAZENAR RESULTADOS ==========
        resultados_ranking <- rbind(resultados_ranking, data.frame(
          Assinatura = paste0(gene_supra, " - ", gene_infra),
          Gene_Supra = gene_supra,
          Gene_Infra = gene_infra,
          Media_Doente = media_doente,
          Media_Saudavel = media_saudavel,
          Diferenca_Medias = diff_medias,
          Var_Doente = var_doente,
          Var_Saudavel = var_saudavel,
          T_Statistic = t_stat,
          P_Valor = p_valor,
          Cohen_s_d = cohens_d,
          Var_Ratio = var_ratio,
          Overlap_Index = overlap_index,
          stringsAsFactors = FALSE
        ))
      }
    }
  }
  
  # ==================== RANKING DAS ASSINATURAS ====================
  
  if(nrow(resultados_ranking) > 0) {
    
    # Criar colunas de ranking para diferentes critérios
    resultados_ranking <- resultados_ranking %>%
      mutate(
        # Ranking por T-statistic (maior = melhor)
        Rank_T = rank(-T_Statistic, ties.method = "min"),
        # Ranking por Cohen's d (maior = melhor)
        Rank_Cohens = rank(-Cohen_s_d, ties.method = "min"),
        # Ranking por p-valor (menor = melhor)
        Rank_P = rank(P_Valor, ties.method = "min"),
        # Ranking por diferença de médias (maior = melhor)
        Rank_Diff = rank(-Diferenca_Medias, ties.method = "min"),
        # Ranking por variância combinada (menor = melhor estabilidade)
        Rank_Var = rank(Var_Doente + Var_Saudavel, ties.method = "min"),
        # Ranking por sobreposição (menor = melhor separação)
        Rank_Overlap = rank(Overlap_Index, ties.method = "min"),
        # Score combinado (soma dos ranks - menor = melhor)
        Score_Combinado = Rank_T + Rank_Cohens + Rank_P + Rank_Diff + Rank_Overlap
      ) %>%
      arrange(Score_Combinado) %>%
      mutate(
        Rank_Final = row_number(),
        # Adicionar classificação qualitativa
        Classificacao = case_when(
          Rank_Final <= 3 ~ "Excelente",
          Rank_Final <= 6 ~ "Muito Boa",
          Rank_Final <= 9 ~ "Boa",
          Rank_Final <= 12 ~ "Moderada",
          TRUE ~ "Regular"
        )
      )
    
    # ==================== EXIBIR RANKING ====================
    
    cat("\n📊 RANKING DAS ASSINATURAS (por score combinado):\n")
    cat(strrep("-", 100), "\n")
    
    ranking_exibicao <- resultados_ranking %>%
      dplyr:: select(
        Rank_Final,
        Assinatura,
        Diferenca_Medias,
        T_Statistic,
        P_Valor,
        Cohen_s_d,
        Overlap_Index,
        Score_Combinado,
        Classificacao
      ) %>%
      mutate(
        Diferenca_Medias = round(Diferenca_Medias, 3),
        T_Statistic = round(T_Statistic, 3),
        P_Valor = format(P_Valor, scientific = TRUE, digits = 3),
        Cohen_s_d = round(Cohen_s_d, 3),
        Overlap_Index = round(Overlap_Index, 4)
      )
    
    print(ranking_exibicao)
    
    # ==================== TOP 3 ASSINATURAS ====================
    
    cat("\n" + strrep("=", 80) + "\n")
    cat("🏆 TOP 3 MELHORES ASSINATURAS\n")
    cat(strrep("=", 80), "\n")
    
    top3 <- resultados_ranking %>% head(3)
    
    for(i in 1:nrow(top3)) {
      cat("\n🔹", top3$Assinatura[i], "\n")
      cat("   📈 T-statistic:", round(top3$T_Statistic[i], 3), "\n")
      cat("   📉 P-valor:", format(top3$P_Valor[i], scientific = TRUE, digits = 3), "\n")
      cat("   📊 Cohen's d (tamanho do efeito):", round(top3$Cohen_s_d[i], 3), "\n")
      cat("   🎯 Diferença de médias:", round(top3$Diferenca_Medias[i], 3), "\n")
      cat("   🔄 Índice de sobreposição:", round(top3$Overlap_Index[i], 4), "\n")
      
      # Interpretação do Cohen's d
      if(top3$Cohen_s_d[i] > 0.8) {
        cat("   💪 Tamanho do efeito: GRANDE (>0.8)\n")
      } else if(top3$Cohen_s_d[i] > 0.5) {
        cat("   💪 Tamanho do efeito: MÉDIO (>0.5)\n")
      } else if(top3$Cohen_s_d[i] > 0.2) {
        cat("   💪 Tamanho do efeito: PEQUENO (>0.2)\n")
      } else {
        cat("   💪 Tamanho do efeito: MUITO PEQUENO\n")
      }
    }
    
    # ==================== GRÁFICO DE RANKING ====================
    
    # Gráfico de barras com as melhores assinaturas
    p_ranking <- ggplot(resultados_ranking %>% head(10), 
                        aes(x = reorder(Assinatura, -T_Statistic), 
                            y = T_Statistic, 
                            fill = -log10(P_Valor))) +
      geom_bar(stat = "identity", width = 0.7) +
      scale_fill_gradient(low = "lightblue", high = "darkred", 
                          name = "-log10(p-valor)") +
      labs(
        title = "Top 10 Assinaturas por T-statistic",
        subtitle = paste0("GSE262787 - ", saudavel_grupo, " vs ", doente_grupo),
        x = "Assinatura",
        y = "T-statistic (maior = melhor discriminação)"
      ) +
      theme_classic() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
      )
    
    print(p_ranking)
    ggsave("Ranking_Assinaturas_Tstat_GSE262787.png", 
           p_ranking, width = 12, height = 7, dpi = 300)
    cat("\n✅ Gráfico de ranking salvo: Ranking_Assinaturas_Tstat_GSE262787.png\n")
    
    # ==================== SCATTERPLOT DAS MELHORES ASSINATURAS ====================
    
    # Plotar as 4 melhores assinaturas em um grid
    top4_assinaturas <- resultados_ranking %>% head(4)
    plot_list_top <- list()
    
    for(i in 1:nrow(top4_assinaturas)) {
      gene_supra <- top4_assinaturas$Gene_Supra[i]
      gene_infra <- top4_assinaturas$Gene_Infra[i]
      
      # Preparar dados
      diff_plot_data <- z_gene_long %>%
        filter(Gene %in% c(gene_supra, gene_infra)) %>%
        select(Amostra, Gene, Zscore, Grupo) %>%
        pivot_wider(names_from = Gene, values_from = Zscore) %>%
        mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
      
      p <- ggplot(diff_plot_data, aes(x = Grupo, y = Diferenca, color = Grupo, shape = Grupo)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
        geom_jitter(width = 0.2, height = 0, size = 4, alpha = 0.8) +
        stat_summary(fun = mean, geom = "point", size = 5, shape = 18, color = "black", alpha = 0.8) +
        scale_color_manual(values = c("AKI" = "deepskyblue", "pFUS_UC" = "darkorange")) +
        scale_shape_manual(values = c("AKI" = 16, "pFUS_UC" = 17)) +
        labs(
          title = paste0("#", i, ": ", gene_supra, " - ", gene_infra),
          y = "Diferença (Z-score)",
          x = "Grupo",
          color = "Grupo",
          shape = "Grupo",
          caption = paste0("t = ", round(top4_assinaturas$T_Statistic[i], 2),
                           " | p = ", format(top4_assinaturas$P_Valor[i], scientific = TRUE, digits = 2))
        ) +
        theme_classic() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
          plot.caption = element_text(size = 8, color = "gray40"),
          legend.position = "none"
        )
      
      plot_list_top[[i]] <- p
    }
    
    # Combinar os 4 gráficos
    if(length(plot_list_top) == 4) {
      library(patchwork)
      graficos_top <- (plot_list_top[[1]] + plot_list_top[[2]]) / 
        (plot_list_top[[3]] + plot_list_top[[4]]) +
        plot_annotation(
          title = "Top 4 Assinaturas por T-statistic",
          subtitle = paste0("GSE262787 - Melhores combinações SUPRA vs INFRA"),
          theme = theme(
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
            plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
          )
        )
      
      print(graficos_top)
      ggsave("Top4_Assinaturas_GSE262787.png", 
             graficos_top, width = 12, height = 10, dpi = 300)
      cat("✅ Gráfico das top 4 assinaturas salvo: Top4_Assinaturas_GSE262787.png\n")
    }
    
    # ==================== SALVAR RESULTADOS COMPLETOS ====================
    
    write.csv(resultados_ranking, "Ranking_Assinaturas_GSE262787.csv", row.names = FALSE)
    cat("\n✅ Arquivo salvo: Ranking_Assinaturas_GSE262787.csv\n")
    
    # ==================== RESUMO DO RANKING ====================
    
    cat("\n" + strrep("=", 80) + "\n")
    cat("📊 RESUMO DO RANKING\n")
    cat(strrep("=", 80), "\n")
    cat("Total de assinaturas analisadas:", nrow(resultados_ranking), "\n")
    cat("Assinaturas Excelentes (Rank ≤ 3):", sum(resultados_ranking$Rank_Final <= 3), "\n")
    cat("Assinaturas Muito Boas (Rank 4-6):", sum(resultados_ranking$Rank_Final >= 4 & resultados_ranking$Rank_Final <= 6), "\n")
    cat("Assinaturas Boas (Rank 7-9):", sum(resultados_ranking$Rank_Final >= 7 & resultados_ranking$Rank_Final <= 9), "\n")
    
    # Melhor assinatura
    melhor <- resultados_ranking %>% head(1)
    cat("\n🏆 MELHOR ASSINATURA:\n")
    cat("   ", melhor$Assinatura, "\n")
    cat("   T-statistic:", round(melhor$T_Statistic, 3), "\n")
    cat("   Cohen's d:", round(melhor$Cohen_s_d, 3), "\n")
    cat("   P-valor:", format(melhor$P_Valor, scientific = TRUE, digits = 3), "\n")
    
  } else {
    cat("❌ Nenhuma assinatura foi calculada.\n")
  }
  
  cat("\n" + strrep("=", 80) + "\n")
  cat("✅ ANÁLISE DE RANKING CONCLUÍDA!\n")
  cat(strrep("=", 80) + "\n")
  
  # ==================== ANÁLISE DE DIFERENÇAS E RANKING DE ASSINATURAS ====================
  # ==================== DIFFERENCE ANALYSIS AND SIGNATURE RANKING ====================
  
  # Português: Calcular teste t, variância e integrar FDR da classificação para rankear as melhores assinaturas
  # English: Calculate t-test, variance and integrate classification FDR to rank the best signatures
  
  cat("\n" + strrep("=", 80) + "\n")
  cat("📊 ANÁLISE DE DIFERENÇAS E RANKING DE ASSINATURAS (COM FDR DA CLASSIFICAÇÃO)\n")
  cat(strrep("=", 80) + "\n\n")
  
  # ==================== CALCULAR MÉTRICAS PARA CADA ASSINATURA ====================
  
  resultados_ranking <- data.frame()
  
  for (gene_supra in genes_supra_presentes) {
    for (gene_infra in genes_infra_presentes) {
      
      # Calcular diferença
      diff_data <- z_gene_long %>%
        dplyr::filter(Gene %in% c(gene_supra, gene_infra)) %>%
        dplyr::select(Amostra, Gene, Zscore, Grupo) %>%
        pivot_wider(names_from = Gene, values_from = Zscore) %>%
        mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
      
      # Separar grupos
      doente_vals <- diff_data$Diferenca[diff_data$Grupo == doente_grupo]
      saudavel_vals <- diff_data$Diferenca[diff_data$Grupo == saudavel_grupo]
      
      if(length(doente_vals) >= 2 && length(saudavel_vals) >= 2) {
        
        # ========== TESTE T ==========
        t_test <- t.test(doente_vals, saudavel_vals, var.equal = FALSE)
        
        # ========== ESTATÍSTICAS DESCRITIVAS ==========
        media_doente <- mean(doente_vals, na.rm = TRUE)
        media_saudavel <- mean(saudavel_vals, na.rm = TRUE)
        var_doente <- var(doente_vals, na.rm = TRUE)
        var_saudavel <- var(saudavel_vals, na.rm = TRUE)
        
        # ========== MÉTRICAS DE DISCRIMINAÇÃO ==========
        diff_medias <- abs(media_saudavel - media_doente)
        t_stat <- abs(t_test$statistic)
        p_valor <- t_test$p.value
        
        # Cohen's d (tamanho do efeito)
        pooled_sd <- sqrt((var_doente + var_saudavel) / 2)
        cohens_d <- diff_medias / pooled_sd
        
        # Razão de variâncias (F)
        var_ratio <- max(var_doente, var_saudavel) / min(var_doente, var_saudavel)
        
        # Índice de sobreposição
        overlap_index <- 2 * pnorm(-abs(media_saudavel - media_doente) / 
                                     sqrt((var_doente + var_saudavel) / 2))
        
        # ========== ARMAZENAR RESULTADOS ==========
        resultados_ranking <- rbind(resultados_ranking, data.frame(
          Assinatura = paste0(gene_supra, " - ", gene_infra),
          Gene_Supra = gene_supra,
          Gene_Infra = gene_infra,
          Media_Doente = media_doente,
          Media_Saudavel = media_saudavel,
          Diferenca_Medias = diff_medias,
          Var_Doente = var_doente,
          Var_Saudavel = var_saudavel,
          T_Statistic = t_stat,
          P_Valor = p_valor,
          Cohen_s_d = cohens_d,
          Var_Ratio = var_ratio,
          Overlap_Index = overlap_index,
          stringsAsFactors = FALSE
        ))
      }
    }
  }
  
  # ==================== INTEGRAR FDR DA CLASSIFICAÇÃO ====================
  
  # Juntar o FDR calculado anteriormente (resultados_fdr) com os resultados_ranking
  if(exists("resultados_fdr") && nrow(resultados_fdr) > 0 && nrow(resultados_ranking) > 0) {
    
    resultados_ranking <- resultados_ranking %>%
      left_join(resultados_fdr %>% dplyr::select(Assinatura, FDR, FOR, Acurácia, TP, FP, TN, FN), 
                by = "Assinatura")
    
    cat("\n✅ FDR da classificação integrado ao ranking!\n")
    
  } else {
    cat("\n⚠️ Dados de FDR não disponíveis. Calculando FDR a partir dos p-valores...\n")
    
    # Fallback: calcular FDR a partir dos p-valores
    resultados_ranking <- resultados_ranking %>%
      arrange(P_Valor) %>%
      mutate(
        Rank_P_FDR = rank(P_Valor, ties.method = "min"),
        FDR = P_Valor * n() / Rank_P_FDR,
        FDR = pmin(FDR, 1)
      )
  }
  
  # ==================== RANKING DAS ASSINATURAS ====================
  
  if(nrow(resultados_ranking) > 0) {
    
    # Criar colunas de ranking para diferentes critérios
    resultados_ranking <- resultados_ranking %>%
      mutate(
        # Ranking por T-statistic (maior = melhor)
        Rank_T = rank(-T_Statistic, ties.method = "min"),
        # Ranking por Cohen's d (maior = melhor)
        Rank_Cohens = rank(-Cohen_s_d, ties.method = "min"),
        # Ranking por p-valor (menor = melhor)
        Rank_P = rank(P_Valor, ties.method = "min"),
        # Ranking por FDR (menor = melhor) - IMPORTANTE
        Rank_FDR = rank(FDR, ties.method = "min"),
        # Ranking por diferença de médias (maior = melhor)
        Rank_Diff = rank(-Diferenca_Medias, ties.method = "min"),
        # Ranking por variância combinada (menor = melhor estabilidade)
        Rank_Var = rank(Var_Doente + Var_Saudavel, ties.method = "min"),
        # Ranking por sobreposição (menor = melhor separação)
        Rank_Overlap = rank(Overlap_Index, ties.method = "min"),
        # Ranking por acurácia (maior = melhor)
        Rank_Acurácia = rank(-Acurácia, ties.method = "min"),
        # Score combinado (soma dos ranks - menor = melhor)
        # FDR tem peso 3 por ser a métrica mais importante
        Score_Combinado = Rank_T + Rank_Cohens + Rank_P + (3 * Rank_FDR) + Rank_Diff + Rank_Overlap + Rank_Acurácia
      ) %>%
      arrange(Score_Combinado) %>%
      mutate(
        Rank_Final = row_number(),
        # Classificação qualitativa baseada no FDR
        Classificacao_FDR = case_when(
          FDR < 0.05 ~ "Excelente (FDR < 5%)",
          FDR < 0.10 ~ "Boa (FDR < 10%)",
          FDR < 0.20 ~ "Moderada (FDR < 20%)",
          TRUE ~ "Baixa (FDR ≥ 20%)"
        ),
        # Classificação geral combinada
        Classificacao = case_when(
          Rank_Final <= 3 & FDR < 0.05 ~ "Excelente",
          Rank_Final <= 6 & FDR < 0.10 ~ "Muito Boa",
          Rank_Final <= 9 & FDR < 0.20 ~ "Boa",
          Rank_Final <= 12 ~ "Moderada",
          TRUE ~ "Regular"
        )
      )
    
    # ==================== EXIBIR RANKING ====================
    
    cat("\n📊 RANKING DAS ASSINATURAS (com FDR da classificação):\n")
    cat(strrep("-", 120), "\n")
    
    ranking_exibicao <- resultados_ranking %>%
      dplyr::select(
        Rank_Final,
        Assinatura,
        Diferenca_Medias,
        T_Statistic,
        P_Valor,
        FDR,
        Acurácia,
        Cohen_s_d,
        Score_Combinado,
        Classificacao_FDR,
        Classificacao
      ) %>%
      mutate(
        Diferenca_Medias = round(Diferenca_Medias, 3),
        T_Statistic = round(T_Statistic, 3),
        P_Valor = format(P_Valor, scientific = TRUE, digits = 3),
        FDR = sprintf("%.1f%%", FDR * 100),
        Acurácia = sprintf("%.1f%%", Acurácia * 100),
        Cohen_s_d = round(Cohen_s_d, 3)
      )
    
    print(ranking_exibicao)
    
    # ==================== TOP 3 ASSINATURAS ====================
    
    cat("\n" + strrep("=", 80) + "\n")
    cat("🏆 TOP 3 MELHORES ASSINATURAS (considerando FDR)\n")
    cat(strrep("=", 80), "\n")
    
    top3 <- resultados_ranking %>% head(3)
    
    for(i in 1:nrow(top3)) {
      cat("\n🔹", top3$Assinatura[i], "\n")
      cat("   📈 T-statistic:", round(top3$T_Statistic[i], 3), "\n")
      cat("   📉 P-valor:", format(top3$P_Valor[i], scientific = TRUE, digits = 3), "\n")
      cat("   🎯 FDR (classificação):", sprintf("%.1f%%", top3$FDR[i] * 100), "\n")
      cat("   ✅ Acurácia:", sprintf("%.1f%%", top3$Acurácia[i] * 100), "\n")
      cat("   📊 Cohen's d:", round(top3$Cohen_s_d[i], 3), "\n")
      cat("   🎯 Diferença de médias:", round(top3$Diferenca_Medias[i], 3), "\n")
      cat("   📋 Matriz de confusão: TP=", top3$TP[i], " FP=", top3$FP[i], 
          " TN=", top3$TN[i], " FN=", top3$FN[i], "\n")
      
      # Interpretação
      if(top3$FDR[i] < 0.05) {
        cat("   ✅ FDR excelente: apenas", sprintf("%.1f%%", top3$FDR[i] * 100), "de falsos positivos\n")
      }
      if(top3$Cohen_s_d[i] > 0.8) {
        cat("   💪 Tamanho do efeito: GRANDE (>0.8)\n")
      } else if(top3$Cohen_s_d[i] > 0.5) {
        cat("   💪 Tamanho do efeito: MÉDIO (>0.5)\n")
      } else if(top3$Cohen_s_d[i] > 0.2) {
        cat("   💪 Tamanho do efeito: PEQUENO (>0.2)\n")
      }
    }
    
    # ==================== GRÁFICO DE RANKING ====================
    
    # Gráfico de barras com as melhores assinaturas (colorido por FDR)
    p_ranking <- ggplot(resultados_ranking %>% head(10), 
                        aes(x = reorder(Assinatura, -T_Statistic), 
                            y = T_Statistic, 
                            fill = FDR)) +
      geom_bar(stat = "identity", width = 0.7) +
      scale_fill_gradient(low = "darkgreen", high = "red", 
                          name = "FDR", labels = scales::percent) +
      labs(
        title = "Top 10 Assinaturas por T-statistic",
        subtitle = paste0("GSE262787 - ", saudavel_grupo, " vs ", doente_grupo, 
                          " | Cores representam o FDR da classificação"),
        x = "Assinatura",
        y = "T-statistic (maior = melhor discriminação)"
      ) +
      theme_classic() +
      theme(
        axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
      )
    
    print(p_ranking)
    ggsave("Ranking_Assinaturas_com_FDR_GSE262787.png", 
           p_ranking, width = 12, height = 7, dpi = 300)
    cat("\n✅ Gráfico de ranking salvo: Ranking_Assinaturas_com_FDR_GSE262787.png\n")
    
    # ==================== GRÁFICO FDR vs COHEN'S D ====================
    
    p_fdr_vs_cohens <- ggplot(resultados_ranking, 
                              aes(x = Cohen_s_d, y = -log10(FDR + 0.001), 
                                  color = Classificacao_FDR,
                                  size = Acurácia)) +
      geom_point(alpha = 0.8) +
      geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.7) +
      geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray50", alpha = 0.5) +
      geom_text_repel(data = resultados_ranking %>% head(10),
                      aes(label = Assinatura),
                      size = 3, max.overlaps = 15, show.legend = FALSE) +
      scale_color_manual(values = c(
        "Excelente (FDR < 5%)" = "#006400",
        "Boa (FDR < 10%)" = "#228B22",
        "Moderada (FDR < 20%)" = "gold",
        "Baixa (FDR ≥ 20%)" = "red"
      )) +
      scale_size_continuous(range = c(2, 8), name = "Acurácia", labels = scales::percent) +
      labs(
        title = "FDR da Classificação vs Cohen's d",
        subtitle = paste0("GSE262787 - ", saudavel_grupo, " vs ", doente_grupo,
                          "\nQuanto menor o FDR e maior o Cohen's d, melhor a assinatura"),
        x = "Cohen's d (tamanho do efeito)",
        y = expression(-Log[10](FDR)),
        color = "Classificação FDR"
      ) +
      theme_classic() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
        plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray30"),
        legend.position = "right"
      )
    
    print(p_fdr_vs_cohens)
    ggsave("FDR_vs_Cohens_d_GSE262787.png", 
           p_fdr_vs_cohens, width = 12, height = 8, dpi = 300)
    cat("✅ Gráfico FDR vs Cohen's d salvo: FDR_vs_Cohens_d_GSE262787.png\n")
    
    # ==================== SCATTERPLOT DAS MELHORES ASSINATURAS ====================
    
    # Plotar as 4 melhores assinaturas em um grid
    top4_assinaturas <- resultados_ranking %>% head(4)
    plot_list_top <- list()
    
    for(i in 1:nrow(top4_assinaturas)) {
      gene_supra <- top4_assinaturas$Gene_Supra[i]
      gene_infra <- top4_assinaturas$Gene_Infra[i]
      
      # Preparar dados
      diff_plot_data <- z_gene_long %>%
        filter(Gene %in% c(gene_supra, gene_infra)) %>%
        select(Amostra, Gene, Zscore, Grupo) %>%
        pivot_wider(names_from = Gene, values_from = Zscore) %>%
        mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
      
      p <- ggplot(diff_plot_data, aes(x = Grupo, y = Diferenca, color = Grupo, shape = Grupo)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
        geom_jitter(width = 0.2, height = 0, size = 4, alpha = 0.8) +
        stat_summary(fun = mean, geom = "point", size = 5, shape = 18, color = "black", alpha = 0.8) +
        scale_color_manual(values = c("AKI" = "deepskyblue", "pFUS_UC" = "violetred")) +
        scale_shape_manual(values = c("AKI" = 16, "pFUS_UC" = 17)) +
        labs(
          title = paste0("#", i, ": ", gene_supra, " - ", gene_infra),
          y = "Diferença (Z-score)",
          x = "Grupo",
          color = "Grupo",
          shape = "Grupo",
          caption = paste0("FDR = ", sprintf("%.1f%%", top4_assinaturas$FDR[i] * 100),
                           " | Acurácia = ", sprintf("%.1f%%", top4_assinaturas$Acurácia[i] * 100))
        ) +
        theme_classic() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 11),
          plot.caption = element_text(size = 8, color = "gray40"),
          legend.position = "none"
        )
      
      plot_list_top[[i]] <- p
    }
    
    # Combinar os 4 gráficos
    if(length(plot_list_top) == 4) {
      library(patchwork)
      graficos_top <- (plot_list_top[[1]] + plot_list_top[[2]]) / 
        (plot_list_top[[3]] + plot_list_top[[4]]) +
        plot_annotation(
          title = "Top 4 Assinaturas por Score Combinado (com FDR)",
          subtitle = paste0("GSE262787 - Melhores combinações SUPRA vs INFRA | FDR < 5% é excelente"),
          theme = theme(
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
            plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
          )
        )
      
      print(graficos_top)
      ggsave("Top4_Assinaturas_com_FDR_GSE262787.png", 
             graficos_top, width = 12, height = 10, dpi = 300)
      cat("✅ Gráfico das top 4 assinaturas salvo: Top4_Assinaturas_com_FDR_GSE262787.png\n")
    }
    
    # ==================== SALVAR RESULTADOS COMPLETOS ====================
    
    write.csv(resultados_ranking, "Ranking_Assinaturas_com_FDR_GSE262787.csv", row.names = FALSE)
    cat("\n✅ Arquivo salvo: Ranking_Assinaturas_com_FDR_GSE262787.csv\n")
    
    # ==================== RESUMO DO RANKING ====================
    
    cat("\n" + strrep("=", 80) + "\n")
    cat("📊 RESUMO DO RANKING COM FDR\n")
    cat(strrep("=", 80), "\n")
    cat("Total de assinaturas analisadas:", nrow(resultados_ranking), "\n")
    cat("Assinaturas com FDR < 5% (Excelente):", sum(resultados_ranking$FDR < 0.05, na.rm = TRUE), "\n")
    cat("Assinaturas com FDR < 10% (Boa):", sum(resultados_ranking$FDR < 0.10, na.rm = TRUE), "\n")
    cat("Assinaturas com FDR < 20% (Moderada):", sum(resultados_ranking$FDR < 0.20, na.rm = TRUE), "\n\n")
    cat("Assinaturas Excelentes (Rank ≤ 3 e FDR < 5%):", 
        sum(resultados_ranking$Rank_Final <= 3 & resultados_ranking$FDR < 0.05, na.rm = TRUE), "\n")
    
    # Melhor assinatura
    melhor <- resultados_ranking %>% head(1)
    cat("\n🏆 MELHOR ASSINATURA:\n")
    cat("   ", melhor$Assinatura, "\n")
    cat("   T-statistic:", round(melhor$T_Statistic, 3), "\n")
    cat("   Cohen's d:", round(melhor$Cohen_s_d, 3), "\n")
    cat("   FDR:", sprintf("%.1f%%", melhor$FDR * 100), "\n")
    cat("   Acurácia:", sprintf("%.1f%%", melhor$Acurácia * 100), "\n")
    
  } else {
    cat("❌ Nenhuma assinatura foi calculada.\n")
  }
  
  cat("\n" + strrep("=", 80) + "\n")
  cat("✅ ANÁLISE DE RANKING COM FDR CONCLUÍDA!\n")
  cat(strrep("=", 80) + "\n")
  
  # ==================== PLOTS DAS ASSINATURAS COM INFORMAÇÕES DO RANKING ====================
  # ==================== SIGNATURE PLOTS WITH RANKING INFORMATION ====================
  
  cat("\n" + strrep("=", 80) + "\n")
  cat("📊 PLOTS DAS ASSINATURAS COM INFORMAÇÕES DO RANKING\n")
  cat(strrep("=", 80) + "\n\n")
  
  # Verificar se resultados_ranking existe
  if(!exists("resultados_ranking") || nrow(resultados_ranking) == 0) {
    cat("❌ resultados_ranking não encontrado. Execute a análise de ranking primeiro.\n")
  } else {
    
    # Corrigir a acurácia (se estiver como proporção, converter para percentual)
    if(max(resultados_ranking$Acurácia, na.rm = TRUE) <= 1) {
      resultados_ranking$Acurácia <- resultados_ranking$Acurácia * 100
      cat("✅ Acurácia convertida de proporção para percentual\n")
    }
    
    # Função para plotar assinatura
    plot_signature <- function(gene_supra, gene_infra, rank_info) {
      
      diff_plot_data <- z_gene_long %>%
        dplyr::filter(Gene %in% c(gene_supra, gene_infra)) %>%
        dplyr::select(Amostra, Gene, Zscore, Grupo) %>%
        pivot_wider(names_from = Gene, values_from = Zscore) %>%
        mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
      
      # Criar subtítulo com informações
      subtitulo <- paste0(
        "Rank #", rank_info$Rank_Final,
        " | FDR: ", sprintf("%.1f%%", rank_info$FDR * 100),
        " | Acurácia: ", sprintf("%.1f%%", rank_info$Acurácia),
        " | Cohen's d: ", round(rank_info$Cohen_s_d, 2)
      )
      
      ggplot(diff_plot_data, aes(x = Grupo, y = Diferenca, color = Grupo, shape = Grupo)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
        geom_jitter(width = 0.2, height = 0, size = 4, alpha = 0.8) +
        scale_color_manual(values = c("AKI" = "deepskyblue", "pFUS_UC" = "violetred")) +
        scale_shape_manual(values = c("AKI" = 16, "pFUS_UC" = 17)) +
        labs(
          title = paste0(gene_supra, " - ", gene_infra),
          subtitle = subtitulo,
          y = "Diferença (Z-score)",
          x = "Grupo",
          color = "Grupo",
          shape = "Grupo"
        ) +
        theme_classic() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
          plot.subtitle = element_text(hjust = 0.5, size = 8, color = "gray30"),
          legend.position = "bottom",
          axis.text = element_text(size = 10),
          axis.title = element_text(size = 11, face = "bold")
        )
    }
    
    # Gerar plots para todas as assinaturas
    n_total_plots <- nrow(resultados_ranking)
    signature_plots <- list()
    
    cat(sprintf("🎯 Gerando %d plots de assinaturas...\n", n_total_plots))
    
    for(i in 1:n_total_plots) {
      rank_info <- resultados_ranking[i, ]
      p <- plot_signature(rank_info$Gene_Supra, rank_info$Gene_Infra, rank_info)
      signature_plots[[i]] <- p
      
      # Salvar individualmente
      ggsave(paste0("Signature_Rank", i, "_", rank_info$Gene_Supra, "_vs_", rank_info$Gene_Infra, "_GSE262787A.png"),
             p, width = 7, height = 6, dpi = 300)
    }
    
    cat(sprintf("✅ %d plots individuais salvos!\n", n_total_plots))
    
    # ==================== ORGANIZAR EM GRIDS DE 4 ASSINATURAS ====================
    
    library(patchwork)
    
    # Número de grids necessários (cada grid com 4 plots)
    n_grids <- ceiling(n_total_plots / 4)
    
    cat(sprintf("\n📐 Organizando %d assinaturas em %d grids de 4 plots cada...\n", n_total_plots, n_grids))
    
    for(g in 1:n_grids) {
      # Índices dos plots para este grid
      idx_start <- (g - 1) * 4 + 1
      idx_end <- min(g * 4, n_total_plots)
      
      plots_grid <- signature_plots[idx_start:idx_end]
      
      # Organizar conforme o número de plots no grid
      n_plots_grid <- length(plots_grid)
      
      if(n_plots_grid == 4) {
        # Grid 2x2
        grid_plot <- (plots_grid[[1]] + plots_grid[[2]]) / 
          (plots_grid[[3]] + plots_grid[[4]])
      } else if(n_plots_grid == 3) {
        # Grid 2x2 com um espaço vazio
        grid_plot <- (plots_grid[[1]] + plots_grid[[2]]) / 
          (plots_grid[[3]] + plot_spacer())
      } else if(n_plots_grid == 2) {
        # Grid 1x2
        grid_plot <- plots_grid[[1]] + plots_grid[[2]]
      } else {
        # Apenas um plot
        grid_plot <- plots_grid[[1]]
      }
      
      # Adicionar anotação
      grid_plot <- grid_plot +
        plot_annotation(
          title = paste0("Assinaturas GSE262787 - Grid ", g, " (Ranks ", idx_start, "-", idx_end, ")"),
          subtitle = "Ranking baseado em T-statistic, Cohen's d, FDR, Acurácia e Overlap",
          theme = theme(
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
            plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
          )
        )
      
      # Salvar grid
      nome_arquivo <- paste0("Signatures_Grid", g, "_GSE262787.png")
      ggsave(nome_arquivo, grid_plot, width = 14, height = 10, dpi = 300)
      cat(sprintf("✅ Grid %d salvo: %s (assinaturas %d-%d)\n", g, nome_arquivo, idx_start, idx_end))
      
      # Print do grid
      print(grid_plot)
    }
    
    # ==================== TABELA RESUMO ====================
    
    tabela_resumo <- resultados_ranking %>%
      head(10) %>%
      dplyr::select(Rank = Rank_Final, Assinatura, Cohen_s_d, FDR, Acurácia, TP, FP, TN, FN) %>%
      dplyr::mutate(
        Cohen_s_d = round(Cohen_s_d, 3),
        FDR = sprintf("%.1f%%", FDR * 100),
        Acurácia = sprintf("%.1f%%", Acurácia)
      )
    
    cat("\n📊 TABELA RESUMO DAS TOP 10 ASSINATURAS:\n")
    print(tabela_resumo)
    write.csv(tabela_resumo, "Resumo_Assinaturas_GSE262787.csv", row.names = FALSE)
    
  }
  
  cat("\n" + strrep("=", 80) + "\n")
  cat("✅ PLOTS DAS ASSINATURAS CONCLUÍDOS!\n")
  cat(strrep("=", 80) + "\n")