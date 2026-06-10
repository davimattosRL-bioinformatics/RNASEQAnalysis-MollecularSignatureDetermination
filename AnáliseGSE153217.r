# =====================================================================
# ANÁLISE DE DADOS DE RNA-SEQ - ESTUDO GSE153217
# RNA-SEQ DATA ANALYSIS - GSE153217 STUDY
# =====================================================================

# ==================== CONFIGURAÇÃO INICIAL / INITIAL SETUP ====================

# Português: Carregar bibliotecas necessárias para análise
# English: Load required libraries for analysis

library(tidyverse)      # Manipulação de dados / Data manipulation
library(GEOquery)       # Download de dados do GEO / GEO data download
library(DESeq2)         # Análise de expressão diferencial / Differential expression
library(factoextra)     # Visualzação PCA / PCA visualization
library(FactoMineR)     # Análise multivariada / Multivariate analysis
library(dplyr)          # Manipulação de dados / Data manipulation

# ==================== IMPORTAR METADADOS / IMPORT METADATA ====================

# Português: Baixar e processar metadados do estudo GEO
# English: Download and process GEO study metadata

id <- 'GSE153217'  # Identificador do estudo / Study identifier

# Baixar dados do GEO / Download GEO data
gse <- getGEO(id)
gse <- gse[[1]]  # Extrair primeiro objeto / Extract first object

# Extrair dados fenotípicos / Extract phenotypic data
pdata <- pData(gse)

# Criar dataframe de metadados simplificado / Create simplified metadata dataframe
samples_gsm <- pdata$geo_accession
mdados <- data.frame(
  geo_accession = samples_gsm,
  row.names = samples_gsm
)

# Definir grupos experimentais / Define experimental groups
# ND = Nefropatia Diabética / Diabetic Nephropathy
# ND+CTM = Nefropatia Diabética + Células Tronco Mesenquimais / Diabetic Nephropathy + Mesenchymal Stem Cells
mdados$grupo <- c("ND", "ND", "ND", "ND", "ND", "ND",
                  "ND+CTM's", "ND+CTM's", "ND+CTM's", "ND+CTM's", "ND+CTM's", "ND+CTM's")

# ==================== CARREGAR DADOS DE CONTAGEM / LOAD COUNT DATA ====================

# Português: Carregar dados de contagem bruta
# English: Load raw count data

counts <- read.table(
  "~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE3/GSE153217_analysis_counts.csv",
  header = TRUE,
  row.names = 1,
  sep = ",",
  check.names = FALSE
)

# Ajustar nomes das colunas / Adjust column names
counts <- column_to_rownames(counts, var = 'feature_id')
colnames(counts) <- samples_gsm

# Verificar correspondência entre dados / Check data matching
all(colnames(counts) == rownames(mdados))  # TRUE se corresponder / TRUE if matches

# Arredondar contagens / Round counts
counts <- round(counts)

# ==================== FILTRAGEM INICIAL E ANÁLISE EXPLORATÓRIA / INITIAL FILTERING AND EXPLORATORY ANALYSIS ====================

# Português: Identificar e remover possíveis outliers
# English: Identify and remove potential outliers

# Dendrograma para identificar padrões / Dendrogram to identify patterns
source("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/Scripts TCC/color_dend.R")
library(dendextend)

color_dend(exp=counts, grupos=mdados$grupo)


# Primeira filtragem baseada em inspeção visual / First filtering based on visual inspection
counts.filtered <- counts %>% dplyr::select(-GSM4635974, -GSM4635976)

# Segunda filtragem para análise final / Second filtering for final analysis
counts.filtered2 <- counts %>% dplyr::select(GSM4635968, GSM4635970, GSM4635972, GSM4635975)

# Filtrar metadados correspondentes / Filter corresponding metadata
mdados.filtered <- mdados[c(3, 5, 7, 10), ]

# Visualizar dendrograma / Visualize dendrogram
color_dend(exp = counts.filtered2, grupos = mdados.filtered$grupo)

# ==================== CONFIGURAÇÃO PARA ANÁLISE DE EXPRESSÃO DIFERENCIAL / SETUP FOR DIFFERENTIAL EXPRESSION ANALYSIS ====================

# Português: Preparar dados para análise DESeq2
# English: Prepare data for DESeq2 analysis

# Definir fatores e referência / Define factors and reference
mdados.filtered$grupo <- factor(mdados.filtered$grupo)
mdados.filtered$grupo <- relevel(mdados.filtered$grupo, ref = "ND")  # ND como referência / ND as reference

# ==================== PIPELINE DESEQ2 / DESEQ2 PIPELINE ====================

# Português: Análise padrão de expressão diferencial
# English: Standard differential expression analysis

# 1. Criar objeto DESeqDataSet / Create DESeqDataSet object
dds <- DESeqDataSetFromMatrix(
  countData = counts.filtered2,
  colData = mdados.filtered,
  design = ~grupo  # Fórmula de design / Design formula
)

# 2. Pré-filtragem: remover genes com baixa expressão / Pre-filtering: remove lowly expressed genes
keep <- rowSums(counts(dds) >= 10) >= 2  # Mantém genes com ≥10 reads em ≥2 amostras / Keep genes with ≥10 reads in ≥2 samples
dds <- dds[keep, ]

# 3. Executar análise DESeq2 / Run DESeq2 analysis
dds <- DESeq(dds)

# 4. Transformação VST para visualização / VST transformation for visualization
vsd <- vst(dds, blind = FALSE)

# 5. Extrair resultados / Extract results
res <- results(dds)
res <- as.data.frame(res)

# ==================== FILTRAGEM DE DEGs COM DIFERENTES LIMIARES / DEG FILTERING WITH DIFFERENT THRESHOLDS ====================

# Português: Aplicar múltiplos critérios de significância
# English: Apply multiple significance criteria

# NOTA: Este estudo utiliza p-value ao invés de padj para algumas análises
# NOTE: This study uses p-value instead of padj for some analyses

# Com padj ajustado / With adjusted padj
padjres1.0 <- res %>% filter(abs(log2FoldChange) > 1, padj < 0.05)
padjres1.25 <- res %>% filter(abs(log2FoldChange) > 1.25, padj < 0.05)
padjres1.5 <- res %>% filter(abs(log2FoldChange) > 1.5, padj < 0.05)
padjres2 <- res %>% filter(abs(log2FoldChange) > 2, padj < 0.05)

# Com p-value (não ajustado) / With p-value (not adjusted)
res1.0 <- res[abs(res$log2FoldChange) > 1.0 & res$pvalue < 0.05 & !is.na(res$pvalue), ]
res1.25 <- res[abs(res$log2FoldChange) > 1.25 & res$pvalue < 0.05 & !is.na(res$pvalue), ]  # SELECIONADO / SELECTED
res1.5 <- res[abs(res$log2FoldChange) > 1.5 & res$pvalue < 0.05 & !is.na(res$pvalue), ]
res2.0 <- res[abs(res$log2FoldChange) > 2 & res$pvalue < 0.05 & !is.na(res$pvalue), ]

# ==================== ANOTAÇÃO DE GENES / GENE ANNOTATION ====================

# Português: Converter IDs ENSEMBL para símbolos gênicos (rato)
# English: Convert ENSEMBL IDs to gene symbols (rat)

# Instalar pacote de anotação / Install annotation package
BiocManager::install("org.Rn.eg.db")  # Pacote para Rattus norvegicus / Package for Rattus norvegicus
library(org.Rn.eg.db)

# Carregar clusterProfiler / Load clusterProfiler
BiocManager::install("clusterProfiler")
library(clusterProfiler)

# Converter IDs / Convert IDs
gene_anno <- bitr(
  rownames(res),
  fromType = 'ENSEMBL',
  toType = c('SYMBOL', 'ENTREZID'),
  OrgDb = org.Rn.eg.db
)

# Adicionar anotações aos resultados / Add annotations to results
res <- res %>%
  rownames_to_column(var = 'ENSEMBL') %>%
  left_join(., gene_anno, by = "ENSEMBL") %>%
  na.omit()  # Remover genes sem anotação / Remove unannotated genes

# ==================== VISUALIZAÇÃO: ANÁLISE DE COMPONENTES PRINCIPAIS (PCA) / VISUALIZATION: PRINCIPAL COMPONENT ANALYSIS (PCA) ====================

# Português: PCA para verificar agrupamento das amostras
# English: PCA to check sample clustering

# Carregar dados TPM para visualização / Load TPM data for visualization
tpm <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE3/GSE153217_analysis_counts.csv")
tpm <- column_to_rownames(tpm, var = 'gene_id')

# Adicionar anotações aos dados TPM / Add annotations to TPM data
tpm <- tpm %>%
  rownames_to_column('ENSEMBL') %>%
  left_join(., gene_anno, by = "ENSEMBL")

# Executar PCA com dados filtrados / Run PCA with filtered data
pca.filtered <- PCA(t(counts.filtered2), graph = FALSE)

# Gerar gráfico PCA / Generate PCA plot
PCAPLOT <- fviz_pca_ind(
  pca.filtered,
  title = "",
  geom.ind = "point",
  pointshape = 21,
  pointsize = 4,
  mean.point = FALSE,
  fill = mdados.filtered$grupo,
  addEllipses = FALSE,  # Sem elipses neste caso / No ellipses in this case
  repel = FALSE
) +
  theme_classic() +
  scale_fill_manual(values = c('deepskyblue', 'violetred'), name = 'Grupo') +
  scale_color_manual(values = c('deepskyblue', 'violetred'), name = 'Grupo') +
  coord_cartesian(
    xlim = c(-150, 150),
    ylim = c(-150, 150)
  )

print(PCAPLOT)
ggsave('PCA_NDvsNDCTM.png', width = 6, height = 4, dpi = 300)

# ==================== VISUALIZAÇÃO: HEATMAP / VISUALIZATION: HEATMAP ====================

# Português: Mapa de calor dos genes mais diferencialmente expressos
# English: Heatmap of most differentially expressed genes

library(pheatmap)

# Preparar dados para heatmap / Prepare data for heatmap
# Selecionar top 250 genes por fold-change / Select top 250 genes by fold-change
counts.heatmap <- tpm %>%
  arrange(desc(abs(res$log2FoldChange[match(ENSEMBL, res$ENSEMBL)]))) %>%
  distinct(SYMBOL, .keep_all = TRUE) %>%  # Manter único símbolo / Keep unique symbol
  na.omit() %>%
  dplyr::select(ENSEMBL, GSM4635968, GSM4635970, GSM4635972, GSM4635975, SYMBOL, ENTREZID)

# Criar anotações / Create annotations
ann <- mdados.filtered %>%
  dplyr::select(grupo) %>%
  rename('Group' = grupo)

# Gerar heatmap / Generate heatmap
pheatmap(
  counts.heatmap[, 2:5],
  scale = 'row',  # Escalar por linha / Scale by row
  show_rownames = FALSE,
  cluster_cols = TRUE,
  treeheight_row = 0,
  color = colorRampPalette(c('#175290', '#55a1fa', 'white', '#fe0131', 'darkred'))(100),
  annotation_col = ann,
  annotation_colors = list(
    Group = c(ND = 'deepskyblue', `ND+CTM's` = 'violetred')
  )
)

# ==================== VISUALIZAÇÃO: MATRIZ DE CORRELAÇÃO / VISUALIZATION: CORRELATION MATRIX ====================

# Português: Avaliar similaridade entre todas as amostras
# English: Assess similarity between all samples

cor_matrix <- cor(counts.filtered2, method = "pearson")

# Criar anotações para todas as amostras / Create annotations for all samples
ann_full <- mdados %>%
  dplyr::select(grupo) %>%
  rename('Group' = grupo)

pheatmap(
  cor_matrix,
  main = NA,
  color = colorRampPalette(c("white", "#55a1fa", "#175290"))(100),
  display_numbers = FALSE,
  show_rownames = FALSE,
  number_format = "%.2f",
  annotation_col = ann_full,
  annotation_row = ann_full,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  fontsize = 10,
  fontsize_number = 8,
  border_color = NA,
  annotation_colors = list(
    Group = c(ND = 'deepskyblue', `ND+CTM's` = 'violetred')
  )
)

# ==================== VISUALIZAÇÃO: VOLCANO PLOT / VISUALIZATION: VOLCANO PLOT ====================

# Português: Gráfico de vulcão para visualizar significância vs magnitude
# English: Volcano plot to visualize significance vs magnitude

library(EnhancedVolcano)

# Definir cores para diferentes categorias / Define colors for different categories
keyvals <- ifelse(
  res$padj >= 0.05, "gray30",
  ifelse(
    res$log2FoldChange <= -1, '#175290',
    ifelse(res$log2FoldChange >= 1, '#fe0131', "gray30")
  )
)

keyvals[is.na(keyvals)] <- "gray30"

# Nomear categorias / Name categories
names(keyvals)[keyvals == '#fe0131'] <- "Supraexpressos"
names(keyvals)[keyvals == "gray30"] <- "Não significantes"
names(keyvals)[keyvals == '#175290'] <- "Infraexpressos"

# Gerar volcano plot / Generate volcano plot
EnhancedVolcano(
  res,
  lab = " ",
  title = NULL,
  subtitle = NULL,
  caption = NULL,
  ylim = c(0, -log10(10e-47)),
  x = 'log2FoldChange',
  y = 'pvalue',
  pCutoffCol = 'padj',
  pCutoff = 0.05,
  FCcutoff = 1.25,
  colCustom = keyvals
)

# ==================== EXPORTAÇÃO DE RESULTADOS / RESULTS EXPORT ====================

# Português: Salvar tabela de expressão transformada
# English: Save transformed expression table

expr_table <- assay(vsd) %>%
  as.data.frame() %>%
  rownames_to_column("ENSEMBL") %>%
  left_join(gene_anno, by = "ENSEMBL") %>%
  dplyr::select(ENSEMBL, SYMBOL, everything())

write.csv(expr_table, "GSE3Expressao_Transformada_VST.csv", row.names = FALSE)

# Português: Anotar e exportar DEGs com diferentes limiares
# English: Annotate and export DEGs with different thresholds

# Função para processar e exportar DEGs / Function to process and export DEGs
process_and_export_degs <- function(res_data, suffix) {
  # Anotar / Annotate
  gene_anno_temp <- bitr(
    rownames(res_data),
    fromType = 'ENSEMBL',
    toType = c('SYMBOL', 'ENTREZID'),
    OrgDb = org.Rn.eg.db
  )
  
  res_data <- res_data %>%
    rownames_to_column(var = 'ENSEMBL') %>%
    left_join(., gene_anno_temp, by = "ENSEMBL") %>%
    na.omit()
  
  # Exportar / Export
  write.csv(
    res_data[, c("ENSEMBL", "SYMBOL", "ENTREZID", "log2FoldChange", "pvalue", "padj")],
    paste0("GSE3DEG_LFC", suffix, ".csv"),
    row.names = FALSE
  )
  
  return(res_data)
}

# Processar cada conjunto de DEGs / Process each DEG set
res1.0 <- process_and_export_degs(res1.0, "1.0")
padjres1.25 <- process_and_export_degs(padjres1.25, "1.25")
res1.5 <- process_and_export_degs(res1.5, "1.5")
res2.0 <- process_and_export_degs(res2.0, "2.0")

# ==================== ANÁLISE DESCRITIVA DE DEGs / DESCRIPTIVE ANALYSIS OF DEGs ====================

# Português: Gráfico de barras para contagem de DEGs
# English: Bar plot for DEG count

library(ggplot2)

# Usar limiar LFC > 1.25 (selecionado) / Use threshold LFC > 1.25 (selected)
degs <- padjres1.25

# Contar genes UP e DOWN / Count UP and DOWN genes
count_degs <- data.frame(
  Regulation = c("SUPRA", "INFRA"),
  Count = c(
    sum(degs$log2FoldChange < 0, na.rm = TRUE),   # UP em CTM / UP in MSCs
    sum(degs$log2FoldChange > 0, na.rm = TRUE)    # DOWN em CTM / DOWN in MSCs
  ),
  Color = c("#fe0131", "#175290")
)

print(count_degs)

# Gráfico de barras melhorado / Enhanced bar plot
ggplot(count_degs, aes(x = Regulation, y = Count, fill = Regulation)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = Count), vjust = 3, size = 8, fontface = "bold") +
  scale_fill_manual(values = c("SUPRA" = "#fe0131", "INFRA" = "#175290")) +
  labs(
    title = "",
    x = "",
    y = "Número de Genes",
    fill = "Regulação"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 11),
    legend.position = "none"
  )

# ==================== DIAGRAMA DE VENN / VENN DIAGRAM ====================

# Português: Visualizar sobreposição entre conjuntos de genes
# English: Visualize overlap between gene sets

library(VennDiagram)

# Calcular contagens / Calculate counts
up_msc <- sum(res$log2FoldChange < 0 & res$padj < 0.05, na.rm = TRUE)
down_msc <- sum(res$log2FoldChange > 0 & res$padj < 0.05, na.rm = TRUE)
nao_degs <- nrow(res) - up_msc - down_msc

# Gerar diagrama / Generate diagram
png("Venn_DEGs_GSE3.png", width = 700, height = 600, res = 300)
grid.draw(
  draw.pairwise.venn(
    area1 = up_msc + nao_degs,
    area2 = down_msc + nao_degs,
    cross.area = nao_degs,
    category = c("UP no CTM", "DOWN no CTM"),
    fill = c("#FF6B6B", "#4ECDC4"),  # Cores alternativas / Alternative colors
    alpha = 0.6,
    cex = 1.5,
    cat.cex = 1.2,
    cat.pos = c(-20, 20),
    cat.dist = c(0.05, 0.05),
    margin = 0.1
  )
)

# Adicionar título / Add title
grid.text("Distribuição de Genes por Regulação - GSE153217",
          x = 0.5, y = 0.95, gp = gpar(cex = 1.3, fontface = "bold"))

# Adicionar legendas / Add legends
grid.text(paste("UP apenas:", up_msc), x = 0.2, y = 0.1, gp = gpar(cex = 1))
grid.text(paste("DOWN apenas:", down_msc), x = 0.8, y = 0.1, gp = gpar(cex = 1))
grid.text(paste("Não-DEGs:", nao_degs), x = 0.5, y = 0.5, gp = gpar(cex = 1.2, fontface = "bold"))

dev.off()

cat("✅ Diagrama de Venn salvo com sucesso!\n")
cat("✅ Venn diagram saved successfully!\n")

# ==================== ANÁLISE DE ENRIQUECIMENTO / ENRICHMENT ANALYSIS ====================

# Português: Identificar vias biológicas enriquecidas
# English: Identify enriched biological pathways

# Carregar scripts personalizados / Load custom scripts
source('run_ORA.R')   # Análise de enriquecimento over-representation / Over-representation analysis
source('run_GSEA.R')  # Análise de enriquecimento de conjuntos gênicos / Gene set enrichment analysis

# Instalar msigdbr / Install msigdbr
BiocManager::install("msigdbr")
library(msigdbr)

# Executar ORA (Over-Representation Analysis)
# NOTA: Verificar se org.Mm.Rn.db existe ou usar org.Rn.eg.db
# NOTE: Check if org.Mm.Rn.db exists or use org.Rn.eg.db
enrich.ora <- run_ORA(
  res = res,
  lfc_threshold = 1.5,
  padj_threshold = 0.05,
  keyType = 'ENTREZID',
  enrich = c('GO', 'WIKIPATHWAYS'),
  OrgDb = org.Rn.eg.db,  # Usar pacote correto para rato / Use correct package for rat
  organismKEGG = 'rno',  # Código para Rattus norvegicus / Code for Rattus norvegicus
  organismWP = 'Rattus norvegicus'
)

# Executar GSEA (Gene Set Enrichment Analysis)
enrich.gsea <- run_GSEA(res = res, org = 'Rattus norvegicus')

# ==================== RESUMO FINAL / FINAL SUMMARY ====================

cat("\n" + strrep("=", 60) + "\n")
cat("RESUMO DA ANÁLISE DO ESTUDO GSE153217\n")
cat("ANALYSIS SUMMARY FOR STUDY GSE153217\n")
cat(strrep("=", 60) + "\n\n")

cat("📊 ESTATÍSTICAS GERAIS / GENERAL STATISTICS:\n")
cat(strrep("-", 40) + "\n")
cat("Total de genes analisados / Total genes analyzed:", nrow(res), "\n")
cat("Amostras analisadas / Samples analyzed: 4 (2 ND + 2 ND+CTM)\n")
cat("Amostras removidas (outliers) / Samples removed (outliers): 2\n\n")

cat("🎯 GENES DIFERENCIALMENTE EXPRESSOS (LFC > 1.25, p < 0.05):\n")
cat(strrep("-", 40) + "\n")
cat("Total DEGs:", nrow(res1.25), "\n")
cat("  • Superexpressos no CTM / Up-regulated in MSCs:", sum(res1.25$log2FoldChange < 0), "\n")
cat("  • Infraexpressos no CTM / Down-regulated in MSCs:", sum(res1.25$log2FoldChange > 0), "\n\n")

cat("📈 COMPARAÇÃO DE LIMIARES / THRESHOLD COMPARISON:\n")
cat(strrep("-", 40) + "\n")
cat("LFC > 1.0, p < 0.05:", nrow(res1.0), "DEGs\n")
cat("LFC > 1.25, p < 0.05:", nrow(res1.25), "DEGs (SELECIONADO / SELECTED)\n")
cat("LFC > 1.5, p < 0.05:", nrow(res1.5), "DEGs\n")
cat("LFC > 2.0, p < 0.05:", nrow(res2.0), "DEGs\n\n")

cat("💾 ARQUIVOS GERADOS / FILES GENERATED:\n")
cat(strrep("-", 40) + "\n")
cat("1. GSE3Expressao_Transformada_VST.csv - Expressão transformada\n")
cat("2. GSE3DEG_LFC1.25.csv - Genes diferencialmente expressos\n")
cat("3. PCA_NDvsNDCTM.png - Análise de componentes principais\n")
cat("4. Venn_DEGs_GSE3.png - Diagrama de Venn\n")
cat("5. Vários heatmaps e gráficos de visualização\n\n")

cat("⚠️  OBSERVAÇÕES IMPORTANTES / IMPORTANT NOTES:\n")
cat(strrep("-", 40) + "\n")
cat("1. Este estudo utiliza p-value (não ajustado) para filtragem principal\n")
cat("2. Foram removidas 2 amostras como potenciais outliers\n")
cat("3. Análise focada em nefropatia diabética (ND) vs ND+CTM\n")
cat("4. Organismo: Rattus norvegicus (rato)\n\n")

cat("✅ ANÁLISE CONCLUÍDA COM SUCESSO!\n")
cat("✅ ANALYSIS COMPLETED SUCCESSFULLY!\n")
cat(strrep("=", 60) + "\n")


# ==================== VOLCANO PLOTS: P-AJUSTADO (LOG vs LINEAR) ====================
# ==================== VOLCANO PLOTS: ADJUSTED P-VALUE (LOG vs LINEAR) ====================

# Português: Volcano plots com padj em escala log e linear, com eixos normais e invertidos
# English: Volcano plots with padj in log and linear scales, with normal and inverted axes

library(ggplot2)
library(ggrepel)

# Preparar dados / Prepare data
volcano_data <- padjres1.25

# Calcular valores para os eixos / Calculate values for axes
volcano_data <- volcano_data %>%
  mutate(
    # P-valor ajustado / Adjusted p-value
    y_padj = padj,
    y_logpadj = -log10(padj),
    
    # Score combinado (usando padj para seleção dos top genes)
    # Combined score (using padj for top gene selection)
    score = abs(log2FoldChange) * y_logpadj,
    
    # Categorizar genes / Categorize genes
    regulation = case_when(
      log2FoldChange < 0 ~ "Superexpresso",
      log2FoldChange > 0 ~ "Infraexpresso"
    ),
    
    # Identificar top 15 genes para destacar / Identify top 15 genes to highlight
    top_gene = ifelse(rank(-score) <= 15, SYMBOL, NA)
  )

# ==================== FUNÇÃO BASE PARA CRIAR VOLCANO PLOT ====================
# ==================== BASE FUNCTION TO CREATE VOLCANO PLOT ====================

create_volcano <- function(data, x_var, y_var, y_label, title, subtitle, 
                           inverted = FALSE, is_log = FALSE) {
  
  # Definir linha de corte de significância / Define significance cutoff line
  sig_cutoff <- 0.05  # para padj / for padj
  
  # Construir gráfico base / Build base plot
  p <- ggplot(data, aes(x = !!sym(x_var), y = !!sym(y_var))) +
    
    # Linhas de referência / Reference lines
    geom_vline(xintercept = c(-1.25, 1.25), linetype = "dashed", color = "gray50", alpha = 0.7) +
    
    # Pontos / Points
    geom_point(aes(color = regulation), size = 2.5, alpha = 0.8) +
    
    # Destacar top genes / Highlight top genes
    geom_point(data = subset(data, !is.na(top_gene)),
               aes(x = !!sym(x_var), y = !!sym(y_var)),
               size = 4, shape = 21, fill = "yellow", color = "black", stroke = 1) +
    
    # Labels dos top genes / Top gene labels
    geom_text_repel(data = subset(data, !is.na(top_gene)),
                    aes(label = top_gene),
                    size = 3.2,
                    box.padding = 0.5,
                    point.padding = 0.3,
                    force = 2,
                    max.overlaps = 20,
                    segment.color = "gray30",
                    segment.size = 0.3) +
    
    # Escalas de cores / Color scales
    scale_color_manual(
      values = c(
        "Superexpresso" = "#fe0131",  # Laranja / Orange
        "Infraexpresso" = "#175290"   # Verde / Green
      )
    ) +
    
    # Labels / Labels
    labs(
      title = title,
      subtitle = subtitle,
      x = expression(Log[2]~Fold~Change),
      y = y_label,
      color = "Regulação",
      caption = "Top 15 genes destacados por |LFC| * -log10(padj)"
    ) +
    
    # Tema / Theme
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray30"),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      axis.text = element_text(size = 9),
      axis.title = element_text(size = 10, face = "bold"),
      plot.caption = element_text(size = 7, color = "gray50", hjust = 0),
      plot.margin = margin(10, 10, 10, 10)
    ) +
    
    # Ajustar eixo X / Adjust X axis
    scale_x_continuous(breaks = seq(floor(min(data$log2FoldChange)), 
                                    ceiling(max(data$log2FoldChange)), 
                                    by = 1))
  
  # Adicionar linha de significância apropriada / Add appropriate significance line
  if (is_log) {
    # Para escala log: linha em -log10(0.05) = 1.301
    p <- p + geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.7)
  } else {
    # Para escala linear: linha em padj = 0.05
    p <- p + geom_hline(yintercept = 0.05, linetype = "dashed", color = "red", alpha = 0.7)
  }
  
  # Configurar eixo Y / Configure Y axis
  if (inverted) {
    if (is_log) {
      # Para escala log invertida / For inverted log scale
      p <- p + scale_y_reverse(
        breaks = seq(0, ceiling(max(data$y_logpadj, na.rm = TRUE)), by = 1),
        expand = expansion(mult = c(0.05, 0.1))
      )
    } else {
      # Para escala linear invertida / For inverted linear scale
      # Determinar breaks apropriados baseado no range dos dados
      max_y <- max(data$y_padj, na.rm = TRUE)
      if (max_y > 0.1) {
        y_breaks <- c(0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 
                      0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
        y_breaks <- y_breaks[y_breaks <= max_y * 1.1]
      } else {
        y_breaks <- seq(0, max_y * 1.1, length.out = 10)
      }
      p <- p + scale_y_reverse(breaks = y_breaks, expand = expansion(mult = c(0.05, 0.1)))
    }
  } else {
    if (is_log) {
      # Para escala log normal / For normal log scale
      p <- p + scale_y_continuous(
        breaks = seq(0, ceiling(max(data$y_logpadj, na.rm = TRUE)), by = 1),
        expand = expansion(mult = c(0.05, 0.1))
      )
    } else {
      # Para escala linear normal / For normal linear scale
      max_y <- max(data$y_padj, na.rm = TRUE)
      if (max_y > 0.1) {
        y_breaks <- c(0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 
                      0.15, 0.2, 0.25, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
        y_breaks <- y_breaks[y_breaks <= max_y * 1.1]
      } else {
        y_breaks <- seq(0, max_y * 1.1, length.out = 10)
      }
      p <- p + scale_y_continuous(breaks = y_breaks, expand = expansion(mult = c(0.05, 0.1)))
    }
  }
  
  return(p)
}

# ==================== PAR 1: P-AJUSTADO EM ESCALA LOG ====================
# ==================== PAIR 1: ADJUSTED P-VALUE IN LOG SCALE ====================

# 1A: -Log10(Padj) - escala log NORMAL
p1a <- create_volcano(
  data = volcano_data,
  x_var = "log2FoldChange",
  y_var = "y_logpadj",
  y_label = expression(-Log[10](P[adj])),
  title = "Volcano Plot - AKI vs AKI+MSC",
  subtitle = "A: -Log10(Padj) | Escala log | Eixo NORMAL",
  inverted = FALSE,
  is_log = TRUE
)

# 1B: -Log10(Padj) - escala log INVERTIDA
p1b <- create_volcano(
  data = volcano_data,
  x_var = "log2FoldChange",
  y_var = "y_logpadj",
  y_label = expression(-Log[10](P[adj])~"(invertido)"),
  title = "Volcano Plot - AKI vs AKI+MSC",
  subtitle = "B: -Log10(Padj) | Escala log | Eixo INVERTIDO",
  inverted = TRUE,
  is_log = TRUE
)

# ==================== PAR 2: P-AJUSTADO EM ESCALA LINEAR ====================
# ==================== PAIR 2: ADJUSTED P-VALUE IN LINEAR SCALE ====================

# 2C: Padj - escala linear NORMAL
p2a <- create_volcano(
  data = volcano_data,
  x_var = "log2FoldChange",
  y_var = "y_padj",
  y_label = "P-ajustado (padj)",
  title = "Volcano Plot - ND+MSC vs ND",
  subtitle = "C: Padj | Escala linear | Eixo NORMAL",
  inverted = FALSE,
  is_log = FALSE
)

# 2D: Padj - escala linear INVERTIDA
p2b <- create_volcano(
  data = volcano_data,
  x_var = "log2FoldChange",
  y_var = "y_padj",
  y_label = "P-ajustado (padj) (invertido)",
  title = "Volcano Plot - AKI vs AKI+MSC",
  subtitle = "D: Padj | Escala linear | Eixo INVERTIDO",
  inverted = TRUE,
  is_log = FALSE
)

# ==================== EXIBIR E SALVAR GRÁFICOS INDIVIDUALMENTE ====================
# ==================== DISPLAY AND SAVE INDIVIDUAL PLOTS ====================

# Exibir cada gráfico / Display each plot
print(p1a)
print(p1b)
print(p2a)
print(p2b)

# Salvar cada gráfico / Save each plot
ggsave("Volcano_Pair1A_LogPadj_Normal.png", plot = p1a, width = 10, height = 7, dpi = 300, bg = "white")
ggsave("Volcano_Pair1B_LogPadj_Invertido.png", plot = p1b, width = 10, height = 7, dpi = 300, bg = "white")
ggsave("Volcano_Pair2A_Padj_Linear_Normal.png", plot = p2a, width = 10, height = 7, dpi = 300, bg = "white")
ggsave("Volcano_Pair2B_Padj_Linear_Invertido.png", plot = p2b, width = 10, height = 7, dpi = 300, bg = "white")

# ==================== VOLCANO PLOT - PADJ LINEAR COM DESTAQUE PERSONALIZADO ====================
# ==================== VOLCANO PLOT - LINEAR PADJ WITH CUSTOM HIGHLIGHT ====================

# Português: Volcano plot com padj em escala linear, destacando genes com:
#           padj < 0.01 E (log2FC < -4 OU log2FC > 5)
# English: Volcano plot with padj in linear scale, highlighting genes with:
#          padj < 0.01 AND (log2FC < -4 OR log2FC > 5)

library(ggplot2)
library(ggrepel)
library(dplyr)

# Preparar dados / Prepare data
# Assumindo que os dados estão em um objeto chamado 'res_outro_dataset'
# Ajuste o nome conforme seu objeto real
volcano_data <- padjres1.25  # <-- MUDAR PARA O NOME DO SEU DATASET

# Verificar se o objeto existe
if(!exists("volcano_data")) {
  stop("Erro: objeto 'res_outro_dataset' não encontrado. Por favor, ajuste o nome da variável.")
}

# Verificar ranges dos dados para ajustar os breaks
cat("📊 RANGE DOS DADOS:\n")
cat("log2FoldChange: [", min(volcano_data$log2FoldChange, na.rm = TRUE), ", ", 
    max(volcano_data$log2FoldChange, na.rm = TRUE), "]\n", sep = "")
cat("padj: [", min(volcano_data$padj, na.rm = TRUE), ", ", 
    max(volcano_data$padj, na.rm = TRUE), "]\n\n", sep = "")

# Criar categorias baseadas nos critérios / Create categories based on criteria
volcano_data <- volcano_data %>%
  mutate(
    # Categorizar genes / Categorize genes
    category = case_when(
      padj < 0.01 & log2FoldChange > 5 ~ "Supraexpresso (LFC > 5, padj < 0.01)",
      padj < 0.01 & log2FoldChange < -4 ~ "Infraexpresso (LFC < -4, padj < 0.01)",
      padj < 0.01 & abs(log2FoldChange) <= 5 & log2FoldChange >= -4 ~ "Significativo (|LFC| ≤ 5, padj < 0.01)",
      padj >= 0.01 & (log2FoldChange > 5 | log2FoldChange < -4) ~ "Alto LFC (|LFC| > limiar, padj ≥ 0.01)",
      TRUE ~ "Não significativo"
    ),
    
    # Identificar genes para destacar com label / Identify genes to highlight with label
    highlight = ifelse(
      padj < 0.01 & (log2FoldChange > 5 | log2FoldChange < -4),
      SYMBOL,
      NA
    ),
    
    # Ordem para plotagem (destacados por último) / Order for plotting (highlighted last)
    plot_order = case_when(
      !is.na(highlight) ~ 3,
      category != "Não significativo" ~ 2,
      TRUE ~ 1
    )
  )

# Contar genes por categoria / Count genes by category
cat_counts <- table(volcano_data$category)
cat("\n📊 CONTAGEM DE GENES POR CATEGORIA:\n")
print(cat_counts)

# Mostrar genes destacados / Show highlighted genes
highlighted_genes <- volcano_data %>%
  filter(!is.na(highlight)) %>%
  dplyr::select(SYMBOL, log2FoldChange, padj) %>%
  arrange(desc(abs(log2FoldChange)))

cat("\n🏆 GENES DESTACADOS (padj < 0.01 e LFC < -4 ou > 5):\n")
if(nrow(highlighted_genes) > 0) {
  print(highlighted_genes)
} else {
  cat("Nenhum gene encontrado com esses critérios.\n")
}

# ==================== VERSÃO 1: EIXO NORMAL ====================
# ==================== VERSION 1: NORMAL AXIS ====================

# Definir limites para as linhas de referência
lfc_superior <- 5
lfc_inferior <- -4
padj_corte <- 0.01

# Criar volcano plot com eixo normal
p_normal <- ggplot(volcano_data, aes(x = log2FoldChange, y = padj)) +
  
  # Linhas de referência / Reference lines
  geom_vline(xintercept = c(lfc_inferior, lfc_superior), 
             linetype = "dashed", color = "gray30", alpha = 0.8, size = 1) +
  geom_hline(yintercept = padj_corte, 
             linetype = "dashed", color = "purple", alpha = 0.8, size = 1) +
  geom_vline(xintercept = c(-1.25, 1.25), 
             linetype = "dotted", color = "gray70", alpha = 0.5) +
  
  # Pontos (ordenados para destacar os importantes por cima)
  geom_point(aes(color = category, order = plot_order), size = 2.5, alpha = 0.8) +
  
  # Destacar genes de interesse com contorno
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
  
  # Escalas de cores / Color scales
  scale_color_manual(
    values = c(
      "Supraexpresso (LFC > 5, padj < 0.01)" = "#fe0131",  # Laranja forte
      "Infraexpresso (LFC < -4, padj < 0.01)" = "#175290",  # Verde forte
      "Significativo (|LFC| ≤ 5, padj < 0.01)" = "#999999", # Cinza
      "Alto LFC (|LFC| > limiar, padj ≥ 0.01)" = "#56B4E9", # Azul claro
      "Não significativo" = "#F0F0F0"                       # Cinza muito claro
    ),
    breaks = c(
      "Supraexpresso (LFC > 5, padj < 0.01)",
      "Infraexpresso (LFC < -4, padj < 0.01)",
      "Significativo (|LFC| ≤ 5, padj < 0.01)",
      "Alto LFC (|LFC| > limiar, padj ≥ 0.01)",
      "Não significativo"
    )
  ) +
  
  # Labels / Labels
  labs(
    title = "Volcano Plot - ND+MSC VS ND",
    subtitle = paste0("Destaque: genes com padj < 0.01 e (LFC < -4 ou LFC > 5) | Eixo NORMAL"),
    x = expression(Log[2]~Fold~Change),
    y = "P-ajustado (padj)",
    color = "Categoria",
    caption = paste0(
      "Genes destacados: ", sum(!is.na(volcano_data$highlight)), "\n",
      "Linhas tracejadas: LFC = ", lfc_inferior, " / ", lfc_superior, " e padj = ", padj_corte, 
      " | Linhas pontilhadas: |LFC| = 1.25"
    )
  ) +
  
  # Tema / Theme
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 9),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 11, face = "bold"),
    plot.caption = element_text(size = 9, color = "gray40", hjust = 0, face = "bold"),
    plot.margin = margin(10, 10, 10, 20)
  ) +
  
  # Ajustar eixos / Adjust axes
  scale_x_continuous(
    breaks = seq(floor(min(volcano_data$log2FoldChange, na.rm = TRUE)), 
                 ceiling(max(volcano_data$log2FoldChange, na.rm = TRUE)), 
                 by = 2),
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  scale_y_continuous(
    breaks = c(0, 0.002, 0.004, 0.006, 0.008, 0.01, 0.012, 0.014, 0.016, 0.018, 0.02,
               0.025, 0.03, 0.035, 0.04, 0.045, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1,
               0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0),
    expand = expansion(mult = c(0.02, 0.05)),
    limits = c(0, min(max(volcano_data$padj, na.rm = TRUE) * 1.05, 1.0))
  )

# Exibir e salvar / Display and save
print(p_normal)


########## CALCULO Z SCORE E ASSINATURA
carregar_vst_definitivo <- function(caminho, nome) {
  dados <- read.csv(caminho, stringsAsFactors = FALSE, check.names = FALSE)
  symbols <- dados[[2]]
  
  # Filtro seguro sem erros de NA
  validos <- !is.na(symbols) & 
    symbols != "" & 
    trimws(symbols) != "" & 
    !duplicated(symbols)
  
  dados <- dados[validos, ]
  symbols <- symbols[validos]
  
  # Colunas 3 até penúltima = amostras
  col_amostras <- 3:(ncol(dados)-1)
  dados_amostras <- dados[, col_amostras, drop = FALSE]
  
  # Converter para numérico
  dados_numericos <- as.data.frame(lapply(dados_amostras, as.numeric))
  rownames(dados_numericos) <- symbols
  
  cat("✅", nome, "-", nrow(dados_numericos), "genes\n")
  return(dados_numericos)
}
vst_gse3 <- carregar_vst_definitivo("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE3/GSE3Expressao_Transformada_VST.csv", "GSE3")

zscore_por_gene <- function(expr_df) {
  # Converter para matriz numérica
  expr_matrix <- as.matrix(expr_df)
  
  # Calcular média e desvio padrão por gene (linha)
  gene_means <- rowMeans(expr_matrix, na.rm = TRUE)
  gene_sd <- apply(expr_matrix, 1, sd, na.rm = TRUE)
  
  # Evitar divisão por zero (substituir SD zero por 1)
  gene_sd[gene_sd == 0] <- 1
  
  # Calcular Z-score: (valor - média_gene) / sd_gene
  z_matrix <- (expr_matrix - gene_means) / gene_sd
  
  # Converter de volta para dataframe
  z_df <- as.data.frame(z_matrix)
  return(z_df)
}

zscore_por_amostra <- function(expr_df) {
  # Converter para matriz numérica
  expr_matrix <- as.matrix(expr_df)
  
  # Calcular média e desvio padrão por amostra (coluna)
  sample_means <- colMeans(expr_matrix, na.rm = TRUE)
  sample_sd <- apply(expr_matrix, 2, sd, na.rm = TRUE)
  
  # Evitar divisão por zero
  sample_sd[sample_sd == 0] <- 1
  
  # Calcular Z-score: (valor - média_amostra) / sd_amostra
  z_matrix <- t((t(expr_matrix) - sample_means) / sample_sd)
  
  # Converter de volta para dataframe
  z_df <- as.data.frame(z_matrix)
  return(z_df)
}

# Aplicar Z-score para cada dataset
cat("\n=== CALCULANDO Z-SCORE ===\n")


# Para GSE1
z_gene_gse3 <- zscore_por_gene(vst_gse3)
z_amostra_gse1 <- zscore_por_amostra(vst_gse3)
cat("GSE1 - Z-score calculado\n")

genes_selecionados <- c('LOC134482856', 'H2az2l3', 'Rpl9-ps31', 'Slc22a13' )

criar_grafico_zscore_com_grupos <- function(zscore_df, dataset_nome, grupos_amostras) {
  
  # Verificar se os genes existem
  genes_presentes <- genes_selecionados[genes_selecionados %in% rownames(zscore_df)]
  
  if (length(genes_presentes) == 0) {
    cat("❌ Nenhum gene encontrado em", dataset_nome, "\n")
    return(NULL)
  }
  
  cat("✅", dataset_nome, "- Plotando genes:", paste(genes_presentes, collapse = ", "), "\n")
  
  # Preparar dados
  dados_plot <- zscore_df[genes_presentes, , drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("Gene") %>%
    pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
    mutate(
      Gene = factor(Gene, levels = genes_selecionados)
    )
  
  # Mapear amostras para grupos
  amostras_ordenadas <- colnames(zscore_df)
  mapa_grupos <- data.frame(
    Amostra = amostras_ordenadas,
    Grupo = grupos_amostras
  )
  
  # Juntar com os dados
  dados_plot <- dados_plot %>%
    left_join(mapa_grupos, by = "Amostra")
  
  # Gráfico
  p <- ggplot(dados_plot, aes(x = Gene, y = Zscore, color = Grupo, group = Amostra)) +
    geom_line(alpha = 0.5, size = 0.6) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray30", size = 0.8) +
    labs(
      title = paste("Z-score -", dataset_nome),
      subtitle = paste(length(genes_presentes), "genes |", ncol(zscore_df), "amostras"),
      x = "Gene",
      y = "Z-score",
      color = "Grupo"
    ) +
    scale_color_manual(values = c(
      "AKI" = "deepskyblue", 
      "CKD" = "steelblue", 
      "ND" = "navy",
      "ND+CTM" = "violetred",
      "uIRI" = "chartreuse"
    )) +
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

# ==============================================================================
# 5. DEFINIR GRUPOS PARA CADA DATASET (AJUSTE CONFORME SEUS DADOS)
# ==============================================================================



grafico_gse3 <- criar_grafico_zscore_com_grupos(z_gene_gse3, "GSE3", mdados.filtered$grupo)

if (!is.null(grafico_gse3)) print(grafico_gse3)

z_gene_gse3 <- rownames_to_column(z_gene_gse3, 'Gene')

# ==================== SCATTERPLOT Z-SCORE POR GENE - GSE153217 ====================
# ==================== Z-SCORE SCATTERPLOT BY GENE - GSE153217 ====================

# Português: Visualização de Z-scores por gene com pontos deslocados por grupo
# English: Z-score visualization by gene with points offset by group

# Primeiro, precisamos criar um dataframe com os grupos para cada amostra
# First, we need to create a dataframe with groups for each sample

# Assumindo que z_gene_gse1 tem colunas: Gene, Amostra1, Amostra2, Amostra3, Amostra4
# e que grupos_gse1 é um vetor nomeado com os grupos de cada amostra

# Transformar dados para formato longo (tidy format)
# Transform data to long format

# Identificar as colunas de amostras (todas exceto a primeira que é 'Gene')
amostras_cols <- colnames(z_gene_gse3)[-1]

# Criar dataframe no formato longo
z_gene_long <- z_gene_gse3 %>%
  pivot_longer(
    cols = all_of(amostras_cols),
    names_to = "Amostra",
    values_to = "Zscore"
  )

# Agora adicionar os grupos baseado no nome da amostra
# Now add groups based on sample name

# Criar um dataframe com os grupos para cada amostra
# (ajuste os nomes das amostras conforme seus dados)
grupos_df <- data.frame(
  Amostra = amostras_cols,
  Grupo = mdados.filtered$grupo
)

# Juntar os grupos ao dataframe longo
z_gene_long <- z_gene_long %>%
  left_join(grupos_df, by = "Amostra")


# Preparar dados para scatterplot com posições separadas
# Prepare data for scatterplot with separate positions
dados_scatter_separado <- z_gene_long %>%
  filter(Gene %in% genes_selecionados) %>%
  mutate(
    # Criar posições X separadas para cada grupo
    Gene_num = as.numeric(factor(Gene, levels = genes_selecionados)),
    Posicao_X = case_when(
      Grupo == "AKI" ~ Gene_num - 0.2,
      Grupo == "AKI+MSC" ~ Gene_num + 0.2,
      TRUE ~ Gene_num  # fallback para outros grupos
    ),
    Gene_Posicao = factor(Gene, levels = genes_selecionados)
  )

# Verificar grupos presentes / Check present groups
cat("Grupos presentes:\n")
print(table(dados_scatter_separado$Grupo))

# Verificar primeiras linhas / Check first rows
cat("\nPrimeiras linhas dos dados preparados:\n")
print(head(dados_scatter_separado))

# ==================== VERSÃO 1: SCATTERPLOT SIMPLES ====================
# ==================== VERSION 1: SIMPLE SCATTERPLOT ====================

# Criar scatterplot / Create scatterplot
scatterplot_separado <- ggplot(dados_scatter_separado, 
                               aes(x = Posicao_X, y = Zscore, 
                                   color = Grupo, shape = Grupo)) +
  
  # Linha de referência em Z=0
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7) +
  
  # Pontos com jitter para evitar sobreposição
  geom_jitter(width = 0.05, height = 0, size = 3, alpha = 0.8) +
  
  # Linhas verticais para separar genes
  geom_vline(
    xintercept = 1:length(genes_selecionados) + 0.5,
    linetype = "dotted", 
    color = "gray80", 
    alpha = 0.7
  ) +
  
  # Cores personalizadas para seus grupos
  scale_color_manual(
    values = c(
      "ND" = "deepskyblue",      # Azul para AKI
      "ND+CTM" = "violetred"     # Rosa/roxo para AKI+MSC
    ),
    labels = c(
      "ND" = "ND",
      "ND+CTM" = "ND+CTM's"
    )
  ) +
  
  # Formas personalizadas para seus grupos
  scale_shape_manual(
    values = c(
      "ND" = 16,      # círculo preenchido
      "ND+CTM" = 17   # triângulo
    ),
    labels = c(
      "ND" = "ND",
      "ND+CTM" = "ND+CTM's"
    )
  ) +
  
  # Configurar eixo X com nomes dos genes
  scale_x_continuous(
    breaks = 1:length(genes_selecionados),
    labels = genes_selecionados,
    name = NULL,
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  
  # Labels
  labs(
    title = "Z-score por Gene - ND+MSC vs ND",
    subtitle = "GSE153217 | Pontos deslocados horizontalmente por grupo",
    y = "Z-score",
    color = "Grupo",
    shape = "Grupo",
    caption = "Linha tracejada: Z=0 | Linhas verticais: separação entre genes"
  ) +
  
  # Tema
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

# Exibir plot
print(scatterplot_separado)

# Salvar
ggsave("Zscore_Scatterplot_GSE59958.png", 
       plot = scatterplot_separado, 
       width = 12, 
       height = 6, 
       dpi = 300, 
       bg = "white")

# ==================== ANÁLISE DE DIFERENÇAS ENTRE GENES SELECIONADOS - GSE153217 ====================

# Genes de interesse
genes_analise <- c("LOC134482856", "H2az2l3", "Rpl9-ps31", "Slc22a13")

# Verificar genes presentes
genes_presentes <- genes_analise[genes_analise %in% unique(z_gene_long$Gene)]
genes_ausentes  <- genes_analise[!genes_analise %in% unique(z_gene_long$Gene)]

cat("\nGenes encontrados:", paste(genes_presentes, collapse = ", "), "\n")
if (length(genes_ausentes) > 0)
  cat("⚠️ Genes NÃO encontrados:", paste(genes_ausentes, collapse = ", "), "\n")

if (length(genes_presentes) < 2)
  stop("❌ Genes insuficientes para análise.")

# Atribuir genes
g1 <- genes_presentes[1]  # LOC134482856
g2 <- genes_presentes[2]  # H2az2l3
g3 <- genes_presentes[3]  # Rpl9-ps31
g4 <- genes_presentes[4]  # Slc22a13

# Combinações de pares
combinacoes <- list(
  list(g1, g3, "LOC134482856_Rpl9ps31"),
  list(g1, g4, "LOC134482856_Slc22a13"),
  list(g2, g3, "H2az2l3_Rpl9ps31"),
  list(g2, g4, "H2az2l3_Slc22a13")
)

# Função para calcular diferença entre dois genes
calcular_diferenca_genes <- function(dados_long, gene1, gene2) {
  dados_filtrados <- dados_long %>%
    filter(Gene %in% c(gene1, gene2))
  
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

# Função para plotar diferença
plot_diferenca <- function(dados, gene1, gene2, titulo) {
  if (is.null(dados) || nrow(dados) == 0) return(NULL)
  
  nome_diferenca <- paste0("Diferenca_", gene1, "_", gene2)
  if (!nome_diferenca %in% names(dados)) return(NULL)
  
  # Coluna temporária com nome fixo — evita !!sym() dentro do aes()
  dados$Diferenca_plot <- dados[[nome_diferenca]]
  
  ggplot(dados, aes(x = Grupo, y = Diferenca_plot, color = Grupo, shape = Grupo)) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", linewidth = 0.8) +
    
    geom_jitter(width = 0.15, height = 0, size = 4, alpha = 0.8) +
    
    
    scale_color_manual(
      values = c("ND" = "deepskyblue", "ND+CTM's" = "violetred"),
      labels = c("ND" = "ND", "ND+CTM's" = "ND+CTM's")
    ) +
    
    scale_shape_manual(
      values = c("ND" = 16, "ND+CTM's" = 17),
      labels = c("ND" = "ND", "ND+CTM's" = "ND+CTM's")
    ) +
    
    labs(
      y        = paste0(gene1, " - ", gene2, " (Z-score)"),
      x        = "Grupo",
      title    = titulo,
      subtitle = paste0("Valores positivos = ", gene1, " > ", gene2,
                        " | Valores negativos = ", gene1, " < ", gene2),
      color   = "Grupo",
      shape   = "Grupo",
    ) +
    
    theme_classic() +
    theme(
      axis.text        = element_text(color = "black", size = 11),
      axis.title       = element_text(size = 11, face = "bold"),
      axis.text.x      = element_text(size = 11),
      legend.position  = "right",
      legend.title     = element_text(face = "bold"),
      plot.title       = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle    = element_text(hjust = 0.5, size = 10, color = "gray30"),
    )
}

# Calcular diferenças e gerar plots
diffs_list <- list()
plot_list  <- list()

for (i in seq_along(combinacoes)) {
  g_a      <- combinacoes[[i]][[1]]
  g_b      <- combinacoes[[i]][[2]]
  nome_comb <- combinacoes[[i]][[3]]
  
  if (!is.null(g_a) && !is.null(g_b)) {
    diff_result <- calcular_diferenca_genes(z_gene_long, g_a, g_b)
    if (!is.null(diff_result))
      diffs_list[[nome_comb]] <- diff_result
  }
}

for (nome in names(diffs_list)) {
  combo  <- combinacoes[[which(sapply(combinacoes, `[[`, 3) == nome)]]
  g1_plot <- combo[[1]]
  g2_plot <- combo[[2]]
  
  p <- plot_diferenca(
    diffs_list[[nome]], g1_plot, g2_plot,
    paste0("Diferença de Expressão: ", g1_plot, " - ", g2_plot)
  )
  
  if (!is.null(p)) {
    plot_list[[nome]] <- p
    print(p)
    ggsave(paste0("Diferenca_GSE153217_", nome, ".png"),
           p, width = 8, height = 6, dpi = 300, bg = "white")
  }
}

# Gráfico combinado 2x2
if (length(plot_list) == 4) {
  library(patchwork)
  graficos_combinados <- (plot_list[[1]] + plot_list[[2]]) /
    (plot_list[[3]] + plot_list[[4]]) +
    plot_annotation(
      title    = "Diferenças de Expressão entre Genes",
      subtitle = "GSE153217 - ND vs ND+CTM's",
      theme    = theme(
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5, size = 12)
      )
    )
  print(graficos_combinados)
  ggsave("Diferencas_Genes_Combinado_GSE153217.png",
         graficos_combinados, width = 14, height = 12, dpi = 300, bg = "white")
}

# ==================== ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA - GSE153217 ====================
# ==================== SIGNATURE CLASSIFICATION ANALYSIS - GSE153217 ====================

# Português: Avaliar se a diferença entre genes consegue classificar corretamente
#           ND (doente) vs ND+CTM's (saudável/regenerado)
# English: Assess whether gene differences correctly classify ND (diseased) vs ND+CTM's (healthy/regenerated)

# Genes da assinatura
genes_analise <- c("LOC134482856", "H2az2l3", "Rpl9-ps31", "Slc22a13")

# Verificar genes presentes
genes_presentes <- genes_analise[genes_analise %in% unique(z_gene_long$Gene)]

cat("\n" + strrep("=", 70) + "\n")
cat("📊 ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA MOLECULAR\n")
cat(strrep("=", 70) + "\n")
cat("Genes da assinatura:", paste(genes_presentes, collapse = ", "), "\n")
cat("Classificação: ND = Doente (Negativo) | ND+CTM's = Saudável (Positivo)\n")
cat("Cutoff: Z-score < 0 = Saudável | Z-score > 0 = Doente\n\n")

# Definir grupos
g1 <- genes_presentes[1]  # LOC134482856
g2 <- genes_presentes[2]  # H2az2l3
g3 <- genes_presentes[3]  # Rpl9-ps31
g4 <- genes_presentes[4]  # Slc22a13

# Calcular todas as combinações e classificação
resultados_classificacao <- data.frame()

for(gene_supra in c(g1, g2)) {
  for(gene_infra in c(g3, g4)) {
    
    # Calcular diferença
    diff_data <- z_gene_long %>%
      filter(Gene %in% c(gene_supra, gene_infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(
        Diferenca = !!sym(gene_supra) - !!sym(gene_infra),
        # Classificação pela assinatura
        Classificado = ifelse(Diferenca < 0, "Saudável", "Doente"),
        # Real
        Real = ifelse(Grupo == "ND+CTM's", "Saudável", "Doente")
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

# ==================== CALCULAR FDR PARA CADA ASSINATURA ====================

cat("\n📊 FDR POR ASSINATURA:\n")
cat(strrep("-", 70), "\n")

resultados_fdr <- data.frame()

for(ass in unique(resultados_classificacao$Assinatura)) {
  
  dados_ass <- resultados_classificacao %>% filter(Assinatura == ass)
  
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

# ==================== FDR COMBINADO (TODAS ASSINATURAS) ====================

cat("\n" + strrep("=", 70) + "\n")
cat("📊 FDR COMBINADO (TODAS AS 4 ASSINATURAS JUNTAS)\n")
cat(strrep("=", 70), "\n")

# Matriz de confusão combinada
tp_total <- sum(resultados_classificacao$Real == "Saudável" & resultados_classificacao$Classificado == "Saudável")
fp_total <- sum(resultados_classificacao$Real == "Doente" & resultados_classificacao$Classificado == "Saudável")
tn_total <- sum(resultados_classificacao$Real == "Doente" & resultados_classificacao$Classificado == "Doente")
fn_total <- sum(resultados_classificacao$Real == "Saudável" & resultados_classificacao$Classificado == "Doente")

total_positivos_classificados <- tp_total + fp_total
total_negativos_classificados <- tn_total + fn_total

fdr_total <- fp_total / total_positivos_classificados
for_total <- fn_total / total_negativos_classificados
acuracia_total <- (tp_total + tn_total) / (tp_total + tn_total + fp_total + fn_total)

cat("\nMatriz de Confusão Combinada:\n")
cat("                  Real\n")
cat("                  Doente  Saudável\n")
cat("   Classificado   -----------------\n")
cat("   Doente         ", sprintf("%3d", tn_total), "    ", sprintf("%3d", fn_total), "\n")
cat("   Saudável       ", sprintf("%3d", fp_total), "    ", sprintf("%3d", tp_total), "\n\n")

cat("📈 FDR COMBINADO:", sprintf("%.1f%%", fdr_total * 100), "\n")
cat("   → Dos", total_positivos_classificados, "casos classificados como SAUDÁVEIS,\n")
cat("     ", fp_total, "são na verdade DOENTES (", sprintf("%.1f%%", fdr_total * 100), ")\n\n")

cat("📉 FOR COMBINADO:", sprintf("%.1f%%", for_total * 100), "\n")
cat("   → Dos", total_negativos_classificados, "casos classificados como DOENTES,\n")
cat("     ", fn_total, "são na verdade SAUDÁVEIS (", sprintf("%.1f%%", for_total * 100), ")\n\n")

cat("✅ Acurácia Global:", sprintf("%.1f%%", acuracia_total * 100), "\n")

# ==================== INTERPRETAÇÃO ====================

cat("\n" + strrep("=", 70) + "\n")
cat("🔍 INTERPRETAÇÃO DO FDR\n")
cat(strrep("=", 70), "\n")

if(fdr_total < 0.05) {
  cat("✅ FDR < 5%: Excelente! A assinatura tem baixa taxa de falsos positivos.\n")
} else if(fdr_total < 0.10) {
  cat("👍 FDR < 10%: Bom. A assinatura tem taxa aceitável de falsos positivos.\n")
} else if(fdr_total < 0.20) {
  cat("⚠️ FDR < 20%: Moderado. Cuidado com os falsos positivos.\n")
} else {
  cat("❌ FDR ≥ 20%: Alto. A assinatura tem muitos falsos positivos.\n")
}

cat("\n💡 Significado:\n")
cat("   • FDR baixo = quando a assinatura diz que a amostra é SAUDÁVEL,\n")
cat("     é muito provável que ela realmente seja saudável.\n")
cat("   • FOR baixo = quando a assinatura diz que a amostra é DOENTE,\n")
cat("     é muito provável que ela realmente seja doente.\n")

# ==================== SALVAR RESULTADOS ====================

# Salvar tabela de classificação
write.csv(resultados_classificacao, "Classificacao_Assinatura_GSE153217.csv", row.names = FALSE)
write.csv(resultados_fdr, "FDR_Assinatura_GSE153217.csv", row.names = FALSE)

cat("\n✅ Arquivos salvos:\n")
cat("   • Classificacao_Assinatura_GSE153217.csv - Classificação por amostra\n")
cat("   • FDR_Assinatura_GSE153217.csv - Resumo FDR por assinatura\n")

# ==================== ANÁLISE DE DIFERENÇAS E RANKING DE ASSINATURAS - GSE153217 ====================
# ==================== DIFFERENCE ANALYSIS AND SIGNATURE RANKING - GSE153217 ====================

# Português: Calcular teste t, FDR e variância para rankear as melhores assinaturas
# English: Calculate t-test, FDR and variance to rank the best signatures

cat("\n" + strrep("=", 80) + "\n")
cat("📊 ANÁLISE DE DIFERENÇAS E RANKING DE ASSINATURAS\n")
cat(strrep("=", 80) + "\n\n")

# Definir grupos (já existentes no script)
doente_grupo <- "ND"
saudavel_grupo <- "ND+CTM's"

# Genes da assinatura (SUPRA e INFRA conforme identificado)
# SUPRA: LOC134482856, H2az2l3 | INFRA: Rpl9-ps31, Slc22a13
genes_supra <- c("LOC134482856", "H2az2l3")
genes_infra <- c("Rpl9-ps31", "Slc22a13")
genes_selecionados <- c(genes_supra, genes_infra)

# Verificar genes presentes
genes_supra_presentes <- genes_supra[genes_supra %in% unique(z_gene_long$Gene)]
genes_infra_presentes <- genes_infra[genes_infra %in% unique(z_gene_long$Gene)]
genes_presentes <- c(genes_supra_presentes, genes_infra_presentes)

cat("🔍 Genes SUPRA encontrados:", paste(genes_supra_presentes, collapse = ", "), "\n")
cat("🔍 Genes INFRA encontrados:", paste(genes_infra_presentes, collapse = ", "), "\n")
cat("📋 Classificação: ND = Doente | ND+CTM's = Saudável\n")
cat("   Cutoff: Z-score < 0 = Saudável | Z-score > 0 = Doente\n\n")

# ==================== CALCULAR MÉTRICAS PARA CADA ASSINATURA ====================

resultados_ranking <- data.frame()

for (gene_supra in genes_supra_presentes) {
  for (gene_infra in genes_infra_presentes) {
    
    # Calcular diferença
    diff_data <- z_gene_long %>%
      filter(Gene %in% c(gene_supra, gene_infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
    
    # Separar grupos
    doente_vals <- diff_data$Diferenca[diff_data$Grupo == doente_grupo]
    saudavel_vals <- diff_data$Diferenca[diff_data$Grupo == saudavel_grupo]
    
    if(length(doente_vals) >= 2 && length(saudavel_vals) >= 2) {
      
      # Teste t
      t_test <- t.test(doente_vals, saudavel_vals, var.equal = FALSE)
      
      # Estatísticas descritivas
      media_doente <- mean(doente_vals, na.rm = TRUE)
      media_saudavel <- mean(saudavel_vals, na.rm = TRUE)
      var_doente <- var(doente_vals, na.rm = TRUE)
      var_saudavel <- var(saudavel_vals, na.rm = TRUE)
      
      # Métricas de discriminação
      diff_medias <- abs(media_saudavel - media_doente)
      t_stat <- abs(t_test$statistic)
      p_valor <- t_test$p.value
      
      # Cohen's d
      pooled_sd <- sqrt((var_doente + var_saudavel) / 2)
      cohens_d <- diff_medias / pooled_sd
      
      # Índice de sobreposição
      overlap_index <- 2 * pnorm(-abs(media_saudavel - media_doente) / 
                                   sqrt((var_doente + var_saudavel) / 2))
      
      # Armazenar
      resultados_ranking <- rbind(resultados_ranking, data.frame(
        Assinatura = paste0(gene_supra, " - ", gene_infra),
        Gene_Supra = gene_supra,
        Gene_Infra = gene_infra,
        Diferenca_Medias = diff_medias,
        T_Statistic = t_stat,
        P_Valor = p_valor,
        Cohen_s_d = cohens_d,
        Overlap_Index = overlap_index,
        stringsAsFactors = FALSE
      ))
    }
  }
}

# ==================== JUNTAR COM FDR EXISTENTE ====================

if(exists("resultados_fdr") && nrow(resultados_fdr) > 0 && nrow(resultados_ranking) > 0) {
  
  resultados_ranking <- resultados_ranking %>%
    left_join(resultados_fdr %>% select(Assinatura, FDR, Acurácia, TP, FP, TN, FN), by = "Assinatura")
  
  # Corrigir acurácia se necessário (converter proporção para percentual)
  if(max(resultados_ranking$Acurácia, na.rm = TRUE) <= 1) {
    resultados_ranking$Acurácia <- resultados_ranking$Acurácia * 100
  }
  if(max(resultados_ranking$FDR, na.rm = TRUE) <= 1) {
    resultados_ranking$FDR <- resultados_ranking$FDR
  }
  
  cat("\n✅ FDR integrado ao ranking!\n")
}

# ==================== RANKING DAS ASSINATURAS ====================

if(nrow(resultados_ranking) > 0) {
  
  # Criar colunas de ranking
  resultados_ranking <- resultados_ranking %>%
    mutate(
      Rank_T = rank(-T_Statistic, ties.method = "min"),
      Rank_Cohens = rank(-Cohen_s_d, ties.method = "min"),
      Rank_P = rank(P_Valor, ties.method = "min"),
      Rank_FDR = rank(FDR, ties.method = "min"),
      Rank_Diff = rank(-Diferenca_Medias, ties.method = "min"),
      Rank_Overlap = rank(Overlap_Index, ties.method = "min"),
      Rank_Acurácia = rank(-Acurácia, ties.method = "min"),
      Score_Combinado = Rank_T + Rank_Cohens + Rank_P + (2 * Rank_FDR) + Rank_Diff + Rank_Overlap + Rank_Acurácia
    ) %>%
    arrange(Score_Combinado) %>%
    mutate(
      Rank_Final = row_number(),
      Classificacao = case_when(
        Rank_Final <= 1 ~ "Excelente",
        Rank_Final <= 2 ~ "Muito Boa",
        Rank_Final <= 3 ~ "Boa",
        TRUE ~ "Moderada"
      ),
      Classificacao_FDR = case_when(
        FDR < 0.05 ~ "Excelente (FDR < 5%)",
        FDR < 0.10 ~ "Boa (FDR < 10%)",
        FDR < 0.20 ~ "Moderada (FDR < 20%)",
        TRUE ~ "Baixa (FDR ≥ 20%)"
      )
    )
  
  # ==================== EXIBIR RANKING ====================
  
  cat("\n📊 RANKING DAS ASSINATURAS (por score combinado):\n")
  cat(strrep("-", 100), "\n")
  
  ranking_exibicao <- resultados_ranking %>%
    select(Rank_Final, Assinatura, T_Statistic, Cohen_s_d, FDR, Acurácia, Score_Combinado, Classificacao) %>%
    mutate(
      T_Statistic = round(T_Statistic, 3),
      Cohen_s_d = round(Cohen_s_d, 3),
      FDR = sprintf("%.1f%%", FDR * 100),
      Acurácia = sprintf("%.1f%%", Acurácia)
    )
  
  print(ranking_exibicao)
  
  # ==================== TOP ASSINATURAS ====================
  
  cat("\n" + strrep("=", 80) + "\n")
  cat("🏆 MELHORES ASSINATURAS\n")
  cat(strrep("=", 80), "\n")
  
  top3 <- resultados_ranking %>% head(3)
  
  for(i in 1:nrow(top3)) {
    cat("\n🔹", top3$Assinatura[i], "\n")
    cat("   📈 T-statistic:", round(top3$T_Statistic[i], 3), "\n")
    cat("   📉 P-valor:", format(top3$P_Valor[i], scientific = TRUE, digits = 3), "\n")
    cat("   🎯 FDR:", sprintf("%.1f%%", top3$FDR[i] * 100), "\n")
    cat("   ✅ Acurácia:", sprintf("%.1f%%", top3$Acurácia[i]), "\n")
    cat("   📊 Cohen's d:", round(top3$Cohen_s_d[i], 3), "\n")
    
    if(top3$Cohen_s_d[i] > 0.8) {
      cat("   💪 Tamanho do efeito: GRANDE (>0.8)\n")
    } else if(top3$Cohen_s_d[i] > 0.5) {
      cat("   💪 Tamanho do efeito: MÉDIO (>0.5)\n")
    } else if(top3$Cohen_s_d[i] > 0.2) {
      cat("   💪 Tamanho do efeito: PEQUENO (>0.2)\n")
    }
  }
  
  # ==================== GRÁFICO DE RANKING ====================
  
  p_ranking <- ggplot(resultados_ranking, 
                      aes(x = reorder(Assinatura, -T_Statistic), 
                          y = T_Statistic, 
                          fill = FDR)) +
    geom_bar(stat = "identity", width = 0.7) +
    scale_fill_gradient(low = "darkgreen", high = "red", 
                        name = "FDR", labels = scales::percent) +
    labs(
      title = "Ranking das Assinaturas - GSE153217",
      subtitle = paste0(saudavel_grupo, " vs ", doente_grupo, " | Ordenado por T-statistic"),
      x = "Assinatura",
      y = "T-statistic (maior = melhor discriminação)"
    ) +
    theme_classic() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
    )
  
  print(p_ranking)
  ggsave("Ranking_Assinaturas_GSE153217.png", p_ranking, width = 10, height = 7, dpi = 300)
  cat("\n✅ Gráfico de ranking salvo: Ranking_Assinaturas_GSE153217.png\n")
  
  # ==================== GRÁFICO FDR vs COHEN'S D ====================
  
  p_fdr_vs_cohens <- ggplot(resultados_ranking, 
                            aes(x = Cohen_s_d, y = -log10(FDR + 0.001), 
                                color = Classificacao_FDR,
                                size = Acurácia)) +
    geom_point(alpha = 0.8) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.7) +
    geom_vline(xintercept = 0.5, linetype = "dashed", color = "gray50", alpha = 0.5) +
    geom_text_repel(aes(label = Assinatura), size = 3, max.overlaps = 15) +
    scale_color_manual(values = c(
      "Excelente (FDR < 5%)" = "#006400",
      "Boa (FDR < 10%)" = "#228B22",
      "Moderada (FDR < 20%)" = "gold",
      "Baixa (FDR ≥ 20%)" = "red"
    )) +
    scale_size_continuous(range = c(2, 8), name = "Acurácia (%)") +
    labs(
      title = "FDR vs Cohen's d - GSE153217",
      x = "Cohen's d (tamanho do efeito)",
      y = expression(-Log[10](FDR)),
      color = "Classificação FDR"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      legend.position = "right"
    )
  
  print(p_fdr_vs_cohens)
  ggsave("FDR_vs_Cohens_d_GSE153217.png", p_fdr_vs_cohens, width = 10, height = 7, dpi = 300)
  cat("✅ Gráfico FDR vs Cohen's d salvo: FDR_vs_Cohens_d_GSE153217.png\n")
  
  # ==================== PLOTS DAS ASSINATURAS ====================
  
  # Função para plotar assinatura
  plot_signature <- function(rank_info) {
    
    diff_plot_data <- z_gene_long %>%
      filter(Gene %in% c(rank_info$Gene_Supra, rank_info$Gene_Infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(Diferenca = !!sym(rank_info$Gene_Supra) - !!sym(rank_info$Gene_Infra))
    
    subtitulo <- paste0(
      "Rank #", rank_info$Rank_Final,
      " | FDR: ", sprintf("%.1f%%", rank_info$FDR * 100),
      " | Acurácia: ", sprintf("%.1f%%", rank_info$Acurácia),
      " | Cohen's d: ", round(rank_info$Cohen_s_d, 2)
    )
    
    ggplot(diff_plot_data, aes(x = Grupo, y = Diferenca, color = Grupo, shape = Grupo)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
      geom_jitter(width = 0.2, height = 0, size = 4, alpha = 0.8) +
      stat_summary(fun = mean, geom = "point", size = 6, shape = 18, color = "black", alpha = 0.9) +
      scale_color_manual(values = c("ND" = "deepskyblue", "ND+CTM's" = "violetred")) +
      scale_shape_manual(values = c("ND" = 16, "ND+CTM's" = 17)) +
      labs(
        title = paste0(rank_info$Gene_Supra, " - ", rank_info$Gene_Infra),
        subtitle = subtitulo,
        y = "Diferença (Z-score)",
        x = "Grupo",
        color = "Grupo",
        shape = "Grupo"
      ) +
      theme_classic() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
        plot.subtitle = element_text(hjust = 0.5, size = 9, color = "gray30"),
        legend.position = "bottom",
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 11, face = "bold")
      )
  }
  
  # Gerar plots individuais
  for(i in 1:nrow(resultados_ranking)) {
    rank_info <- resultados_ranking[i, ]
    p <- plot_signature(rank_info)
    ggsave(paste0("Signature_Rank", i, "_", rank_info$Gene_Supra, "_vs_", rank_info$Gene_Infra, "_GSE153217.png"),
           p, width = 7, height = 6, dpi = 300)
  }
  cat("✅ Plots individuais salvos!\n")
  
  # Grid com as 4 assinaturas
  signature_plots <- list()
  for(i in 1:nrow(resultados_ranking)) {
    signature_plots[[i]] <- plot_signature(resultados_ranking[i, ])
  }
  
  if(length(signature_plots) >= 4) {
    library(patchwork)
    grid_4 <- (signature_plots[[1]] + signature_plots[[2]]) /
      (signature_plots[[3]] + signature_plots[[4]]) +
      plot_annotation(
        title = "Assinaturas - GSE153217",
        subtitle = "ND vs ND+CTM's | Ranking baseado em T-statistic, Cohen's d, FDR, Acurácia",
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
        )
      )
    
    print(grid_4)
    ggsave("Signatures_Grid_GSE153217.png", grid_4, width = 14, height = 10, dpi = 300)
    cat("✅ Grid das assinaturas salvo: Signatures_Grid_GSE153217.png\n")
  }
  
  # ==================== TABELA RESUMO ====================
  
  tabela_resumo <- resultados_ranking %>%
    select(Rank = Rank_Final, Assinatura, Cohen_s_d, FDR, Acurácia, TP, FP, TN, FN) %>%
    mutate(
      Cohen_s_d = round(Cohen_s_d, 3),
      FDR = sprintf("%.1f%%", FDR * 100),
      Acurácia = sprintf("%.1f%%", Acurácia)
    )
  
  cat("\n📊 TABELA RESUMO DAS ASSINATURAS:\n")
  print(tabela_resumo)
  
  # ==================== SALVAR RESULTADOS ====================
  
  write.csv(resultados_ranking, "Ranking_Assinaturas_GSE153217.csv", row.names = FALSE)
  write.csv(tabela_resumo, "Resumo_Assinaturas_GSE153217.csv", row.names = FALSE)
  
  cat("\n✅ Arquivos salvos:\n")
  cat("   • Ranking_Assinaturas_GSE153217.csv - Ranking completo\n")
  cat("   • Resumo_Assinaturas_GSE153217.csv - Tabela resumo\n")
  cat("   • Ranking_Assinaturas_GSE153217.png - Gráfico de ranking\n")
  cat("   • FDR_vs_Cohens_d_GSE153217.png - FDR vs Cohen's d\n")
  cat("   • Signatures_Grid_GSE153217.png - Grid das assinaturas\n")
  
  # ==================== RESUMO FINAL ====================
  
  cat("\n" + strrep("=", 80) + "\n")
  cat("📊 RESUMO DO RANKING\n")
  cat(strrep("=", 80), "\n")
  cat("Total de assinaturas analisadas:", nrow(resultados_ranking), "\n")
  cat("Melhor FDR:", sprintf("%.1f%%", min(resultados_ranking$FDR) * 100), "\n")
  cat("Melhor Acurácia:", sprintf("%.1f%%", max(resultados_ranking$Acurácia)), "\n")
  cat("Maior Cohen's d:", round(max(resultados_ranking$Cohen_s_d), 3), "\n")
  
  melhor <- resultados_ranking %>% head(1)
  cat("\n🏆 MELHOR ASSINATURA:\n")
  cat("   ", melhor$Assinatura, "\n")
  cat("   FDR:", sprintf("%.1f%%", melhor$FDR * 100), "\n")
  cat("   Acurácia:", sprintf("%.1f%%", melhor$Acurácia), "\n")
  cat("   Cohen's d:", round(melhor$Cohen_s_d, 3), "\n")
  
} else {
  cat("❌ Nenhuma assinatura foi calculada.\n")
}

cat("\n" + strrep("=", 80) + "\n")
cat("✅ ANÁLISE DE RANKING CONCLUÍDA!\n")
cat(strrep("=", 80) + "\n")

# ==================== PLOTS DAS ASSINATURAS COM RANKING ====================
# ==================== SIGNATURE PLOTS WITH RANKING ====================

cat("\n" + strrep("=", 80) + "\n")
cat("📊 PLOTS DAS ASSINATURAS COM INFORMAÇÕES DO RANKING\n")
cat(strrep("=", 80) + "\n")

if(exists("resultados_ranking") && nrow(resultados_ranking) > 0) {
  
  # Função para plotar assinatura
  plot_signature <- function(rank_info) {
    
    diff_plot_data <- z_gene_long %>%
      filter(Gene %in% c(rank_info$Gene_Supra, rank_info$Gene_Infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(Diferenca = !!sym(rank_info$Gene_Supra) - !!sym(rank_info$Gene_Infra))
    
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
      scale_color_manual(values = c("ND" = "deepskyblue", "ND+CTM's" = "violetred")) +
      scale_shape_manual(values = c("ND" = 16, "ND+CTM's" = 17)) +
      labs(
        title = paste0(rank_info$Gene_Supra, " - ", rank_info$Gene_Infra),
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
    p <- plot_signature(rank_info)
    signature_plots[[i]] <- p
    
    # Salvar individualmente
    ggsave(paste0("Signature_Rank", i, "_", rank_info$Gene_Supra, "_vs_", rank_info$Gene_Infra, "_GSE153217.png"),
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
        title = paste0("Assinaturas GSE153217 - Grid ", g, " (Ranks ", idx_start, "-", idx_end, ")"),
        subtitle = "Ranking baseado em T-statistic, Cohen's d, FDR, Acurácia e Overlap",
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
        )
      )
    
    # Salvar grid
    nome_arquivo <- paste0("Signatures_Grid", g, "_GSE153217.png")
    ggsave(nome_arquivo, grid_plot, width = 14, height = 10, dpi = 300)
    cat(sprintf("✅ Grid %d salvo: %s (assinaturas %d-%d)\n", g, nome_arquivo, idx_start, idx_end))
    
    # Print do grid
    print(grid_plot)
  }
  
  # ==================== TABELA RESUMO ====================
  
  tabela_resumo <- resultados_ranking %>%
    head(10) %>%
    select(Rank = Rank_Final, Assinatura, Cohen_s_d, FDR, Acurácia, TP, FP, TN, FN) %>%
    mutate(
      Cohen_s_d = round(Cohen_s_d, 3),
      FDR = sprintf("%.1f%%", FDR * 100),
      Acurácia = sprintf("%.1f%%", Acurácia)
    )
  
  cat("\n📊 TABELA RESUMO DAS TOP 10 ASSINATURAS:\n")
  print(tabela_resumo)
  write.csv(tabela_resumo, "Resumo_Assinaturas_GSE153217.csv", row.names = FALSE)
  
}
