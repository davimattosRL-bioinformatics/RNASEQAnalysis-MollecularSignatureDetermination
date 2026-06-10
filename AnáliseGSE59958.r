# =====================================================================
# ANÁLISE DE DADOS DE RNA-SEQ - ESTUDO GSE59958
# RNA-SEQ DATA ANALYSIS - GSE59958 STUDY
# =====================================================================

# ==================== CONFIGURAÇÃO INICIAL / INITIAL SETUP ====================

# Português: Carregar bibliotecas necessárias para análise
# English: Load required libraries for analysis

library(tidyverse)      # Manipulação de dados / Data manipulation
library(GEOquery)       # Download de dados do GEO / GEO data download
library(DESeq2)         # Análise de expressão diferencial / Differential expression
library(factoextra)     # Visualização PCA / PCA visualization
library(FactoMineR)     # Análise multivariada / Multivariate analysis
library(dplyr)          # Manipulação de dados / Data manipulation

# ==================== IMPORTAR METADADOS / IMPORT METADATA ====================

# Português: Baixar e processar metadados do estudo GEO
# English: Download and process GEO study metadata

id <- 'GSE59958'  # Identificador do estudo / Study identifier

# Baixar dados do GEO / Download GEO data
gse <- getGEO(id)
gse <- gse[[1]]  # Extrair primeiro objeto / Extract first object

# Extrair dados fenotípicos / Extract phenotypic data
pdata <- pData(gse)

# Português: Criar variáveis de lesão e tratamento a partir dos títulos
# English: Create lesion and treatment variables from titles

pdata <- pdata %>% 
  mutate(
    lesion = gsub(' .*', '', pdata$title),  # Extrair primeiro termo / Extract first term
    treat = gsub('\\s+\\S+$', '', pdata$`treatment:ch1`),  # Remover último termo / Remove last term
    group = paste(lesion, treat, sep = '_')  # Combinar em grupo / Combine into group
  )

# ==================== CARREGAR DADOS DE EXPRESSÃO / LOAD EXPRESSION DATA ====================

# Português: Carregar dados de contagem (counts) e TPM
# English: Load count data and TPM

# 1. DADOS DE CONTAGEM / COUNT DATA
counts <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE1/GSE59958_analysis_counts.csv")
counts <- column_to_rownames(counts, var = 'gene_id')  # IDs como nomes de linha / IDs as row names

# Verificar correspondência de amostras / Check sample matching
all(colnames(counts) == rownames(pdata))  # TRUE se corresponder / TRUE if matches

# Arredondar contagens / Round counts
counts <- round(counts)

# 2. DADOS TPM (PARA VISUALIZAÇÃO) / TPM DATA (FOR VISUALIZATION)
# Português: TPM é melhor para visualização pois normaliza por tamanho do gene
# English: TPM is better for visualization as it normalizes by gene length

tpm <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE1/GSE59958_analysis_tpm.csv")
tpm <- column_to_rownames(tpm, var = 'gene_id')

# ==================== ANÁLISE EXPLORATÓRIA INICIAL / INITIAL EXPLORATORY ANALYSIS ====================

# Português: PCA com todos os dados para visualizar estrutura global
# English: PCA with all data to visualize global structure

pca <- PCA(t(tpm), graph = FALSE)  # Transpor para PCA / Transpose for PCA

# Visualização PCA / PCA visualization
fviz_pca_ind(pca, 
             title = '',
             geom.ind = "point", 
             pointsize = NA,
             mean.point = FALSE,
             fill.ind = pdata$lesion) +
  theme_classic() +
  geom_point(aes(shape = factor(pdata$treat), 
                 fill = pdata$lesion, 
                 color = pdata$lesion), 
             size = 4) +
  scale_shape_manual(values = c(22, 24), name = 'Cell treatment') +
  scale_fill_manual(values = c('deepskyblue', 'grey', 'violetred', 'green'), 
                    name = 'Cell group') +
  scale_color_manual(values = c('deepskyblue', 'grey', 'violetred', 'green'), 
                     name = 'Cell group')

# Português: Dendrogramas para visualizar similaridade entre amostras
# English: Dendrograms to visualize sample similarity

source("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/Scripts TCC/color_dend.R")
library(dendextend)

# Dendrograma por lesão / Dendrogram by lesion
color_dend(exp = tpm, grupos = pdata$lesion)

# Dendrograma por tratamento / Dendrogram by treatment
color_dend(exp = tpm, grupos = pdata$treat)

# ==================== FILTRAR AMOSTRAS DE INTERESSE / FILTER SAMPLES OF INTEREST ====================

# Português: Focar na comparação AKI vs AKI+MSC
# English: Focus on AKI vs AKI+MSC comparison

# 1. Filtrar apenas AKI e Ctrl / Filter only AKI and Ctrl
pdata.filtered <- pdata %>% 
  filter(lesion %in% c('AKI', 'Ctrl'))

# 2. Renomear para melhor interpretação / Rename for better interpretation
pdata.filtered$lesion <- gsub('Ctrl', 'AKI+MSC', pdata.filtered$lesion)

# 3. Manter apenas tratamento com MSCs / Keep only MSC treatment
pdata.filtered <- pdata.filtered %>% 
  filter(treat == '48h MSC')

# 4. Definir fator e referência / Define factor and reference
pdata.filtered$lesion <- factor(pdata.filtered$lesion)
pdata.filtered$lesion <- relevel(pdata.filtered$lesion, ref = "AKI")

# 5. Filtrar matriz de contagens / Filter count matrix
counts.filtered <- counts[, rownames(pdata.filtered)]

# Verificar correspondência / Check matching
all(colnames(counts.filtered) == rownames(pdata.filtered))

# ==================== ANÁLISE DE EXPRESSÃO DIFERENCIAL / DIFFERENTIAL EXPRESSION ANALYSIS ====================

# Português: Pipeline padrão do DESeq2 para identificar genes diferencialmente expressos
# English: Standard DESeq2 pipeline to identify differentially expressed genes

# 1. Criar objeto DESeqDataSet / Create DESeqDataSet object
dds <- DESeqDataSetFromMatrix(
  countData = counts.filtered,
  colData = pdata.filtered,
  design = ~lesion  # Fórmula de design / Design formula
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

# ==================== ANOTAÇÃO DE GENES / GENE ANNOTATION ====================

# Português: Converter IDs ENSEMBL para símbolos gênicos (rato)
# English: Convert ENSEMBL IDs to gene symbols (mouse)

# Instalar pacote de anotação / Install annotation package
BiocManager::install("org.Mm.eg.db")  # Pacote para Mus musculus / Package for Mus musculus
library(org.Mm.eg.db)

# Carregar clusterProfiler / Load clusterProfiler
BiocManager::install("clusterProfiler")
library(clusterProfiler)

# Converter IDs / Convert IDs
gene_anno <- bitr(
  rownames(res),
  fromType = 'ENSEMBL',
  toType = c('SYMBOL', 'ENTREZID'),
  OrgDb = org.Mm.eg.db
)

# Adicionar anotações aos resultados / Add annotations to results
res <- res %>%
  rownames_to_column(var = 'ENSEMBL') %>%
  left_join(., gene_anno, by = "ENSEMBL") %>%
  na.omit()  # Remover genes sem anotação / Remove unannotated genes

# ==================== FILTRAGEM DE DEGs / DEG FILTERING ====================

# Português: Aplicar diferentes limiares de significância
# English: Apply different significance thresholds

# LFC = Log2 Fold Change (mudança na expressão)
# padj = p-value ajustado (significância estatística)

# Limiares diferentes para análise sensível vs específica
# Different thresholds for sensitive vs specific analysis
res1.0 <- res %>% filter(abs(log2FoldChange) > 1, padj < 0.05)    # Limiar liberal / Liberal threshold
res1.25 <- res %>% filter(abs(log2FoldChange) > 1.25, padj < 0.05) # Limiar moderado / Moderate threshold
res1.5 <- res %>% filter(abs(log2FoldChange) > 1.5, padj < 0.05)   # Limiar conservador / Conservative threshold
res2.0 <- res %>% filter(abs(log2FoldChange) > 2, padj < 0.05)     # Limiar muito conservador / Very conservative threshold

# ==================== VISUALIZAÇÃO DOS DADOS FILTRADOS / FILTERED DATA VISUALIZATION ====================

# Português: PCA com amostras filtradas
# English: PCA with filtered samples

# Filtrar TPM para genes anotados / Filter TPM for annotated genes
tpm.filtered <- tpm[, rownames(pdata.filtered)]
tpm.filtered <- tpm.filtered %>%
  rownames_to_column('ENSEMBL') %>%
  filter(ENSEMBL %in% res$ENSEMBL) %>%
  left_join(., gene_anno, by = "ENSEMBL")

# Dendrograma por filtrado
color_dend(exp = tpm.filtered[,2:5], grupos = pdata.filtered$lesion)

# Executar PCA / Run PCA
pca.filtered <- PCA(t(tpm.filtered[, 2:5]), graph = FALSE)

# Visualização melhorada / Enhanced visualization
PCAPLOT <- fviz_pca_ind(
  pca.filtered,
  title = '',
  geom.ind = "point",
  pointshape = 21,
  pointsize = 4,
  mean.point = FALSE,
  fill = pdata.filtered$lesion,
  addEllipses = TRUE,      # Adicionar elipses de confiança / Add confidence ellipses
  repel = FALSE
) +
  theme_classic() +
  scale_fill_manual(
    values = c('deepskyblue', 'violetred'),
    name = 'Grupo',
    labels = c("IRA", "IRA+CTM's")
  ) +
  scale_color_manual(
    values = c('deepskyblue', 'violetred'),
    name = 'Grupo',
    labels = c("IRA", "IRA+CTM's")
  ) +
  coord_cartesian(
    xlim = c(-150, 150),
    ylim = c(-150, 150)
  )

print(PCAPLOT)
ggsave('PCA_AKIvsMSC.png', width = 6, height = 4, dpi = 300)

# ==================== HEATMAP / MAPA DE CALOR ====================

# Português: Visualizar padrões de expressão dos top genes
# English: Visualize expression patterns of top genes

library(pheatmap)

# Preparar dados para heatmap / Prepare data for heatmap
# Selecionar top todos genes por fold-change / Select ALL genes by fold-change
tpm.heatmap <- tpm.filtered %>%
  arrange(desc(abs(res1.25$log2FoldChange[match(ENSEMBL, res1.25$ENSEMBL)]))) %>%
  distinct(SYMBOL, .keep_all = TRUE) %>%  # Manter único símbolo / Keep unique symbol
  column_to_rownames('SYMBOL') %>%
  select(-ENSEMBL, -ENTREZID) %>%
  na.omit()

# Criar anotações / Create annotations
ann <- pdata.filtered %>%
  select(lesion) %>%
  rename('Group' = lesion) %>%
  mutate(Group = ifelse(Group == "AKI", "IRA", "IRA+CTM's"))

# Gerar heatmap / Generate heatmap
pheatmap(
  tpm.heatmap,
  scale = 'row',  # Escalar por linha / Scale by row
  show_rownames = FALSE,
  treeheight_row = 0,
  color = colorRampPalette(c('#175290', '#55a1fa', 'white', '#fe0131', 'darkred'))(100),
  annotation_col = ann,
  annotation_colors = list(
    Group = c(IRA = 'deepskyblue', `IRA+CTM's` = 'violetred')
  )
)

# ==================== MATRIZ DE CORRELAÇÃO / CORRELATION MATRIX ====================

# Português: Avaliar similaridade entre amostras
# English: Assess similarity between samples

cor_matrix <- cor(tpm.filtered[, 2:5], method = "pearson")

pheatmap(
  cor_matrix,
  main = NA,
  color = colorRampPalette(c("white", "#55a1fa", "#175290"))(100),
  display_numbers = FALSE,
  annotation_col = ann,
  annotation_row = ann,
  annotation_colors = list(
    Group = c(IRA = 'deepskyblue', `IRA+CTM's` = 'violetred')
  )
)

# ==================== VOLCANO PLOT / GRÁFICO DE VULCÃO ====================

# Português: Visualizar significância vs magnitude da mudança
# English: Visualize significance vs magnitude of change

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
names(keyvals)[keyvals == '#175290'] <- "Infraexpressos"
names(keyvals)[keyvals == "gray30"] <- "Não significantes"
names(keyvals)[keyvals == '#fe0131'] <- "Supraexpressos"

# Gerar volcano plot / Generate volcano plot
EnhancedVolcano(
  res,
  lab = " ",
  title = NULL,
  subtitle = NULL,
  caption = NULL,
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
  select(ENSEMBL, SYMBOL, everything())

write.csv(expr_table, "GSE1Expressao_Transformada_VST.csv", row.names = FALSE)

# Português: Exportar DEGs com diferentes limiares
# English: Export DEGs with different thresholds

# Função para exportar consistentemente / Function for consistent export
export_degs <- function(res_data, filename) {
  write.csv(
    res_data[, c("ENSEMBL", "SYMBOL", "ENTREZID", "log2FoldChange", "pvalue", "padj")],
    filename,
    row.names = FALSE
  )
}

export_degs(res1.0, "GSE1DEG_LFC1.0.csv")
export_degs(res1.25, "GSE1DEG_LFC1.25.csv")
export_degs(res1.5, "GSE1DEG_LFC1.5.csv")
export_degs(res2.0, "GSE1DEG_LFC2.0.csv")

# ==================== ANÁLISE DESCRITIVA DE DEGs / DESCRIPTIVE ANALYSIS OF DEGs ====================

# Português: Gráfico de barras para contagem de DEGs
# English: Bar plot for DEG count

library(ggplot2)

# Usar limiar LFC > 1.25 / Use threshold LFC > 1.25
degs <- res1.25

# Contar genes UP e DOWN / Count UP and DOWN genes
count_degs <- data.frame(
  Regulation = c("SUPRA", "INFRA"),
  Count = c(
    sum(degs$log2FoldChange < 0, na.rm = TRUE),   # UP em MSC / UP in MSC
    sum(degs$log2FoldChange > 0, na.rm = TRUE)    # DOWN em MSC / DOWN in MSC
  ),
  Color = c("#fe0131", "#175290")
)

print(count_degs)

# Gráfico de barras melhorado / Enhanced bar plot
ggplot(count_degs, aes(x = Regulation, y = Count, fill = Regulation)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(aes(label = Count), vjust = 6, size = 8, fontface = "bold") +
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
png("Venn_DEGs_Final.png", width = 700, height = 600, res = 300)
grid.draw(
  draw.pairwise.venn(
    area1 = up_msc + nao_degs,
    area2 = down_msc + nao_degs,
    cross.area = nao_degs,
    category = c("UP no MSC", "DOWN no MSC"),
    fill = c("#FF6B6B", "#4ECDC4"),
    alpha = 0.6,
    cex = 1.5,
    cat.cex = 1.2,
    cat.pos = c(-20, 20),
    cat.dist = c(0.05, 0.05),
    margin = 0.1
  )
)

# Adicionar título / Add title
grid.text("Distribuição de Genes por Regulação", 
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

# Executar ORA (Over-Representation Analysis)
enrich.ora <- run_ORA(
  res = res,
  lfc_threshold = 1.5,
  padj_threshold = 0.05,
  keyType = 'ENTREZID',
  enrich = c('GO', 'WIKIPATHWAYS'),
  OrgDb = org.Mm.eg.db,
  organismKEGG = 'mmus',
  organismWP = 'Mus musculus'
)

# Executar GSEA (Gene Set Enrichment Analysis)
library(msigdbr)
enrich.gsea <- run_GSEA(res = res, org = 'Mus musculus')

# ==================== RESUMO FINAL / FINAL SUMMARY ====================

cat("\n" + strrep("=", 60) + "\n")
cat("RESUMO DA ANÁLISE DO ESTUDO GSE59958\n")
cat("ANALYSIS SUMMARY FOR STUDY GSE59958\n")
cat(strrep("=", 60) + "\n\n")

cat("📊 ESTATÍSTICAS GERAIS / GENERAL STATISTICS:\n")
cat(strrep("-", 40) + "\n")
cat("Total de genes analisados / Total genes analyzed:", nrow(res), "\n")
cat("Genes com anotação completa / Fully annotated genes:", nrow(res), "\n\n")

cat("🎯 GENES DIFERENCIALMENTE EXPRESSOS (LFC > 1.25, padj < 0.05):\n")
cat(strrep("-", 40) + "\n")
cat("Total DEGs:", nrow(res1.25), "\n")
cat("  • Superexpressos no MSC / Up-regulated in MSC:", sum(res1.25$log2FoldChange < 0), "\n")
cat("  • Infraexpressos no MSC / Down-regulated in MSC:", sum(res1.25$log2FoldChange > 0), "\n\n")

cat("💾 ARQUIVOS GERADOS / FILES GENERATED:\n")
cat(strrep("-", 40) + "\n")
cat("1. GSE1Expressao_Transformada_VST.csv - Expressão transformada\n")
cat("2. GSE1DEG_LFC1.25.csv - Genes diferencialmente expressos\n")
cat("3. PCA_AKIvsMSC.png - Análise de componentes principais\n")
cat("4. Venn_DEGs_Final.png - Diagrama de Venn\n\n")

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
volcano_data <- res1.25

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
      log2FoldChange < 0 ~ "Infraexpresso",
      log2FoldChange > 0 ~ "Supraexpresso"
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
        "Supraexpresso" = "#fe0131",  # Laranja / Orange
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
  title = "Volcano Plot - AKI vs AKI+MSC",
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
#           padj < 0.018 E |log2FC| > 2.75
# English: Volcano plot with padj in linear scale, highlighting genes with:
#          padj < 0.018 AND |log2FC| > 2.75

library(ggplot2)
library(ggrepel)

# Preparar dados / Prepare data
volcano_data <- res1.25

# Criar categorias baseadas nos critérios / Create categories based on criteria
volcano_data <- volcano_data %>%
  mutate(
    # Categorizar genes / Categorize genes
    category = case_when(
      padj < 0.018 & log2FoldChange > 2.75 ~ "Superexpresso (LFC > 2.75, padj < 0.018)",
      padj < 0.018 & log2FoldChange < -2.75 ~ "Infraexpresso (LFC < -2.75, padj < 0.018)",
      padj < 0.018 & abs(log2FoldChange) <= 2.75 ~ "Significativo (|LFC| ≤ 2.75, padj < 0.018)",
      padj >= 0.018 & abs(log2FoldChange) > 2.75 ~ "Alto LFC (|LFC| > 2.75, padj ≥ 0.018)",
      TRUE ~ "Não significativo"
    ),
    
    # Identificar genes para destacar com label / Identify genes to highlight with label
    highlight = ifelse(
      padj < 0.018 & abs(log2FoldChange) > 2.75,
      SYMBOL,
      NA
    ),
    
    # Criar uma variável de ordenação separada (não dentro do aes)
    plot_order = case_when(
      !is.na(highlight) ~ 3,
      category != "Não significativo" ~ 2,
      TRUE ~ 1
    )
  )

# Ordenar o dataframe para que os genes destacados sejam plotados por último (em cima)
volcano_data <- volcano_data %>% arrange(plot_order)

# Contar genes por categoria / Count genes by category
cat_counts <- table(volcano_data$category)
cat("\n📊 CONTAGEM DE GENES POR CATEGORIA:\n")
print(cat_counts)

# Mostrar genes destacados / Show highlighted genes
highlighted_genes <- volcano_data %>%
  filter(!is.na(highlight)) %>%
  select(SYMBOL, log2FoldChange, padj) %>%
  arrange(desc(abs(log2FoldChange)))

cat("\n🏆 GENES DESTACADOS (|LFC| > 2.75 e padj < 0.018):\n")
print(highlighted_genes)

# ==================== VERSÃO 1: EIXO NORMAL ====================
# ==================== VERSION 1: NORMAL AXIS ====================

# Criar volcano plot com eixo normal
p_normal <- ggplot(volcano_data, aes(x = log2FoldChange, y = padj)) +
  
  # Linhas de referência / Reference lines
  geom_vline(xintercept = c(-2.75, 2.75), linetype = "dashed", color = "gray30", alpha = 0.8, size = 1) +
  geom_hline(yintercept = 0.018, linetype = "dashed", color = "purple", alpha = 0.8, size = 1) +
  geom_vline(xintercept = c(-1.25, 1.25), linetype = "dotted", color = "gray70", alpha = 0.5) +
  
  # Pontos (ordenados pelo plot_order - removido o argumento 'order' do aes)
  geom_point(aes(color = category), size = 2.5, alpha = 0.8) +
  
  # Destacar genes de interesse com contorno / Highlight genes of interest with outline
  geom_point(data = subset(volcano_data, !is.na(highlight)),
             aes(x = log2FoldChange, y = padj),
             size = 5, shape = 21, fill = NA, color = "black", stroke = 1.5) +
  
  # Labels dos genes destacados / Highlighted gene labels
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
      "Superexpresso (LFC > 2.75, padj < 0.018)" = "#fe0131",
      "Infraexpresso (LFC < -2.75, padj < 0.018)" = "#175290",
      "Significativo (|LFC| ≤ 2.75, padj < 0.018)" = "#999999",
      "Alto LFC (|LFC| > 2.75, padj ≥ 0.018)" = "#56B4E9",
      "Não significativo" = "#F0F0F0"
    ),
    breaks = c(
      "Superexpresso (LFC > 2.75, padj < 0.018)",
      "Infraexpresso (LFC < -2.75, padj < 0.018)",
      "Significativo (|LFC| ≤ 2.75, padj < 0.018)",
      "Alto LFC (|LFC| > 2.75, padj ≥ 0.018)",
      "Não significativo"
    )
  ) +
  
  # Labels / Labels
  labs(
    title = "Volcano Plot - AKI+MSC vs AKI",
    subtitle = "Destaque: genes com |LFC| > 2.75 e padj < 0.018 | Eixo NORMAL",
    x = expression(Log[2]~Fold~Change),
    y = "P-ajustado (padj)",
    color = "Categoria",
    caption = paste0(
      "Genes destacados: ", sum(!is.na(volcano_data$highlight)), "\n",
      "Linhas tracejadas: |LFC| = 2.75 e padj = 0.018 | Linhas pontilhadas: |LFC| = 1.25"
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
                 by = 1),
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  scale_y_continuous(
    breaks = c(0, 0.005, 0.01, 0.015, 0.018, 0.02, 0.025, 0.03, 0.035, 0.04, 
               0.045, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1, 0.15, 0.2, 0.25, 0.3),
    expand = expansion(mult = c(0.02, 0.05)),
    limits = c(0, min(max(volcano_data$padj, na.rm = TRUE) * 1.05, 0.3))
  )

# Exibir e salvar / Display and save
# Primeiro, abrir um dispositivo gráfico com dimensões adequadas
dev.new(width = 10, height = 7, noRStudioGD = TRUE)

print(p_normal)

# Salvar
ggsave("Volcano_Linear_Padj_Destaque_LFC2.75_Normal.png", 
       plot = p_normal, 
       width = 13, 
       height = 8, 
       dpi = 300, 
       bg = "white")

# Fechar o dispositivo
dev.off()

cat("✅ Volcano plot salvo: Volcano_Linear_Padj_Destaque_LFC2.75_Normal.png\n")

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
vst_gse1 <- carregar_vst_definitivo("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE1/GSE1Expressao_Transformada_VST.csv", "GSE1")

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
z_gene_gse1 <- zscore_por_gene(vst_gse1)
z_amostra_gse1 <- zscore_por_amostra(vst_gse1)
cat("GSE1 - Z-score calculado\n")

genes_selecionados <- c('Tnn', 'Nccrp1', 'Xlr3b', 'Muc4' )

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
      "DN" = "navy",
      "MSC" = "violetred",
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

# GSE1: 4 amostras -> AKI, AKI, MSC, MSC
grupos_gse1 <- c("AKI", "AKI", "MSC", "MSC")

grafico_gse1 <- criar_grafico_zscore_com_grupos(z_gene_gse1, "GSE1", grupos_gse1)

if (!is.null(grafico_gse1)) print(grafico_gse1)

z_gene_gse1 <- rownames_to_column(z_gene_gse1, 'Gene')

# ==================== SCATTERPLOT Z-SCORE POR GENE - GSE59958 ====================
# ==================== Z-SCORE SCATTERPLOT BY GENE - GSE59958 ====================

# Português: Visualização de Z-scores por gene com pontos deslocados por grupo
# English: Z-score visualization by gene with points offset by group

# Primeiro, precisamos criar um dataframe com os grupos para cada amostra
# First, we need to create a dataframe with groups for each sample

# Assumindo que z_gene_gse1 tem colunas: Gene, Amostra1, Amostra2, Amostra3, Amostra4
# e que grupos_gse1 é um vetor nomeado com os grupos de cada amostra

# Transformar dados para formato longo (tidy format)
# Transform data to long format

# Identificar as colunas de amostras (todas exceto a primeira que é 'Gene')
amostras_cols <- colnames(z_gene_gse1)

# Criar dataframe no formato longo
z_gene_long <- z_gene_gse1 %>%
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
  Grupo = grupos_gse1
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
      "AKI" = "deepskyblue",      # Azul para AKI
      "MSC" = "violetred"     # Rosa/roxo para AKI+MSC
    ),
    labels = c(
      "AKI" = "IRA",
      "MSC" = "IRA+CTM's"
    )
  ) +
  
  # Formas personalizadas para seus grupos
  scale_shape_manual(
    values = c(
      "AKI" = 16,      # círculo preenchido
      "MSC" = 17   # triângulo
    ),
    labels = c(
      "AKI" = "IRA",
      "MSC" = "IRA+CTM's"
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
    title = "Z-score por Gene - AKI vs AKI+MSC",
    subtitle = "GSE59958 | Pontos deslocados horizontalmente por grupo",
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
# ==================== ANÁLISE DE DIFERENÇAS ENTRE GENES SELECIONADOS ====================
# ==================== DIFFERENCE ANALYSIS BETWEEN SELECTED GENES ====================

# Português: Analisar diferenças de expressão entre pares de genes para classificar grupos
# English: Analyze expression differences between gene pairs to classify groups

library(dplyr)

# Genes de interesse / Genes of interest
genes_analise <- c("Tnn", "Nccrp1", "Xlr3b", "Muc4")

# Verificar se todos os genes existem nos dados
genes_presentes <- genes_analise[genes_analise %in% unique(z_gene_long$Gene)]
genes_ausentes <- genes_analise[!genes_analise %in% unique(z_gene_long$Gene)]

cat("\n" + strrep("=", 60) + "\n")
cat("📊 ANÁLISE DE DIFERENÇAS ENTRE GENES\n")
cat(strrep("=", 60) + "\n")
cat("Genes encontrados:", paste(genes_presentes, collapse = ", "), "\n")
if(length(genes_ausentes) > 0) {
  cat("⚠️ Genes NÃO encontrados:", paste(genes_ausentes, collapse = ", "), "\n")
}

# Se não encontrar todos os genes, tente com os nomes exatos
if(length(genes_presentes) < 4) {
  cat("\n🔄 Tentando com nomes alternativos...\n")
  # Tente variações comuns
  genes_alternativos <- c("Tnn", "Nccrp1", "Xlr3b", "Muc4")
  genes_presentes <- genes_alternativos[genes_alternativos %in% unique(z_gene_long$Gene)]
  cat("Genes encontrados (tentativa 2):", paste(genes_presentes, collapse = ", "), "\n")
}

# Se ainda não encontrar, pare com mensagem de erro
if(length(genes_presentes) < 2) {
  stop("❌ ERRO: Não foi possível encontrar genes suficientes para análise. Verifique os nomes.")
}

# ==================== FUNÇÃO PARA CALCULAR DIFERENÇAS ====================
# ==================== FUNCTION TO CALCULATE DIFFERENCES ====================

calcular_diferenca_genes <- function(dados_long, gene1, gene2) {
  
  # Filtrar apenas os dois genes de interesse
  dados_filtrados <- dados_long %>%
    filter(Gene %in% c(gene1, gene2))
  
  # Verificar se temos dados para ambos os genes
  genes_encontrados <- unique(dados_filtrados$Gene)
  if(length(genes_encontrados) < 2) {
    warning(paste("Não foi possível encontrar ambos os genes:", gene1, "e", gene2))
    return(NULL)
  }
  
  # Organizar dados em formato wide para calcular a diferença
  dados_wide <- dados_filtrados %>%
    dplyr::select(Amostra, Gene, Zscore, Grupo) %>%
    pivot_wider(
      names_from = Gene,
      values_from = Zscore
    ) %>%
    # Calcular a diferença (gene1 - gene2)
    mutate(
      Diferenca = !!sym(gene1) - !!sym(gene2)
    ) %>%
    # Manter apenas as colunas necessárias
    dplyr::select(Amostra, Grupo, Diferenca, !!sym(gene1), !!sym(gene2))
  
  return(dados_wide)
}

# ==================== CALCULAR AS 4 COMBINAÇÕES ====================
# ==================== CALCULATE THE 4 COMBINATIONS ====================

# Atribuir genes com base nos encontrados
if(length(genes_presentes) >= 4) {
  g1 <- genes_presentes[1]  # tnn
  g2 <- genes_presentes[2]  # nccrp1
  g3 <- genes_presentes[3]  # xlr3b
  g4 <- genes_presentes[4]  # muc4
} else {
  # Se não tiver todos, use o que tem e avise
  cat("\n⚠️ Apenas", length(genes_presentes), "genes encontrados. Usando combinações possíveis.\n")
  g1 <- genes_presentes[1]
  g2 <- if(length(genes_presentes) >= 2) genes_presentes[2] else NULL
  g3 <- if(length(genes_presentes) >= 3) genes_presentes[3] else NULL
  g4 <- if(length(genes_presentes) >= 4) genes_presentes[4] else NULL
}

# Lista para armazenar resultados
diffs_list <- list()
plot_list <- list()

# Calcular combinações disponíveis
combinacoes <- list(
  list(g1, g3, "tnn_xlr3b"),
  list(g1, g4, "tnn_muc4"),
  list(g2, g3, "nccrp1_xlr3b"),
  list(g2, g4, "nccrp1_muc4")
)

for(i in seq_along(combinacoes)) {
  g_a <- combinacoes[[i]][[1]]
  g_b <- combinacoes[[i]][[2]]
  nome_comb <- combinacoes[[i]][[3]]
  
  if(!is.null(g_a) && !is.null(g_b)) {
    cat("Calculando:", g_a, "-", g_b, "\n")
    diff_result <- calcular_diferenca_genes(z_gene_long, g_a, g_b)
    
    if(!is.null(diff_result)) {
      # Nomear a diferença
      names(diff_result)[3] <- paste0("Diferenca_", g_a, "_", g_b)
      diffs_list[[nome_comb]] <- diff_result
    }
  }
}

# ==================== FUNÇÃO PARA CRIAR SCATTERPLOT ====================
# ==================== FUNCTION TO CREATE SCATTERPLOT ====================

plot_diferenca <- function(dados, gene1, gene2, titulo) {
  
  if(is.null(dados) || nrow(dados) == 0) return(NULL)
  
  nome_diferenca <- paste0("Diferenca_", gene1, "_", gene2)
  
  if(!nome_diferenca %in% names(dados)) return(NULL)
  
  # Renomear coluna para nome fixo — evita !!sym() nas camadas
  dados$Diferenca_plot <- dados[[nome_diferenca]]
  
  ggplot(dados, aes(x = Grupo, y = Diferenca_plot, color = Grupo, shape = Grupo)) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
    
    geom_jitter(width = 0.15, height = 0, size = 4, alpha = 0.8) +
    
    scale_color_manual(
      values = c("AKI" = "#CD0000", "MSC" = "#458B00"),
      labels = c("AKI" = "Rim doente", "MSC" = "Rim saudável/regenerado")
    ) +
    
    scale_shape_manual(
      values = c("AKI" = 17, "MSC" = 16),
      labels = c("AKI" = "Rim doente", "MSC" = "Rim saudável/regenerado")
    ) +
    
    labs(
      y = paste0(gene1, " - ", gene2, " (Z-score)"),
      x = "Grupo",
      title = titulo,
      subtitle = paste0("Valores positivos = ", gene1, " > ", gene2,
                        " | Valores negativos = ", gene1, " < ", gene2),
      color = "Grupo",
      shape = "Grupo",
    ) +
    
    theme_classic() +
    theme(
      axis.text = element_text(color = "black", size = 11),
      axis.title = element_text(size = 11, face = "bold"),
      axis.text.x = element_text(size = 11),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray30")
    )
}

# ==================== CRIAR OS GRÁFICOS ====================
for(nome in names(diffs_list)) {
  dados <- diffs_list[[nome]]
  
  # Extrair nomes dos genes diretamente das combinações, não do nome da chave
  combo <- combinacoes[[which(sapply(combinacoes, `[[`, 3) == nome)]]
  g1_plot <- combo[[1]]
  g2_plot <- combo[[2]]
  
  p <- plot_diferenca(
    dados,
    g1_plot,
    g2_plot,
    paste0("Diferença de Expressão: ", g1_plot, " - ", g2_plot)
  )
  
  if(!is.null(p)) {
    plot_list[[nome]] <- p
    print(p)
    ggsave(paste0("Diferenca_", nome, ".png"),
           p, width = 8, height = 6, dpi = 300, bg = "white")
  }
}
# ==================== GRÁFICOS COMBINADOS ====================
# ==================== COMBINED PLOTS ====================

if(length(plot_list) > 0) {
  # Verificar se patchwork está instalado
  if(!requireNamespace("patchwork", quietly = TRUE)) {
    install.packages("patchwork")
  }
  library(patchwork)
  
  # Combinar em grid 2x2 se tiver 4 plots, ou layout flexível
  if(length(plot_list) == 4) {
    graficos_combinados <- (plot_list[[1]] + plot_list[[2]]) / 
      (plot_list[[3]] + plot_list[[4]]) +
      plot_annotation(
        title = "Diferenças de Expressão entre Genes",
        subtitle = "GSE59958 - AKI vs AKI+MSC",
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          plot.subtitle = element_text(hjust = 0.5, size = 12)
        )
      )
  } else if(length(plot_list) == 2) {
    graficos_combinados <- (plot_list[[1]] + plot_list[[2]]) +
      plot_annotation(
        title = "Diferenças de Expressão entre Genes",
        subtitle = "GSE59958 - AKI vs AKI+MSC",
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          plot.subtitle = element_text(hjust = 0.5, size = 12)
        )
      )
  } else {
    graficos_combinados <- wrap_plots(plot_list, ncol = 2) +
      plot_annotation(
        title = "Diferenças de Expressão entre Genes",
        subtitle = "GSE59958 - AKI vs AKI+MSC",
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
          plot.subtitle = element_text(hjust = 0.5, size = 12)
        )
      )
  }
  
  print(graficos_combinados)
  ggsave("Diferencas_Genes_Combinado.png", graficos_combinados, 
         width = 14, height = 12, dpi = 300, bg = "white")
}

# ==================== TABELA RESUMO ====================
# ==================== SUMMARY TABLE ====================

# Combinar todos os dados de diferença em uma tabela
if(length(diffs_list) > 0) {
  todos_diffs <- bind_rows(diffs_list)
  
  # Calcular estatísticas por grupo para cada diferença
  resumo_diffs <- todos_diffs %>%
    pivot_longer(
      cols = starts_with("Diferenca"),
      names_to = "Comparacao",
      values_to = "Diferenca"
    ) %>%
    group_by(Comparacao, Grupo) %>%
    summarise(
      Media = mean(Diferenca, na.rm = TRUE),
      Mediana = median(Diferenca, na.rm = TRUE),
      DP = sd(Diferenca, na.rm = TRUE),
      Minimo = min(Diferenca, na.rm = TRUE),
      Maximo = max(Diferenca, na.rm = TRUE),
      N = n(),
      .groups = "drop"
    ) %>%
    mutate(
      Comparacao = gsub("Diferenca_", "", Comparacao),
      Comparacao = gsub("_", " - ", Comparacao)
    )
  
  cat("\n📊 RESUMO DAS DIFERENÇAS POR GRUPO:\n")
  print(resumo_diffs)
  
  # Salvar tabela
  write.csv(resumo_diffs, "Resumo_Diferencas_Genes.csv", row.names = FALSE)
  
  # ==================== TESTE ESTATÍSTICO ====================
  # ==================== STATISTICAL TEST ====================
  
  cat("\n📊 TESTES ESTATÍSTICOS (Wilcoxon/Mann-Whitney):\n")
  for(nome_diff in names(diffs_list)) {
    dados <- diffs_list[[nome_diff]]
    nome_coluna <- names(dados)[3]  # Coluna da diferença
    
    # Extrair grupos
    aki_vals <- dados[[nome_coluna]][dados$Grupo == "AKI"]
    msc_vals <- dados[[nome_coluna]][dados$Grupo == "MSC"]
    
    if(length(aki_vals) > 0 && length(msc_vals) > 0) {
      teste <- wilcox.test(aki_vals, msc_vals)
      cat(paste0("\n", gsub("Diferenca_", "", nome_coluna), 
                 " - p-valor: ", format(teste$p.value, digits = 4)))
      
      # Teste t também (opcional)
      teste_t <- t.test(aki_vals, msc_vals)
      cat(paste0(" | t-test: ", format(teste_t$p.value, digits = 4)))
    }
  }
  cat("\n")
}

# ==================== RESUMO FINAL ====================
cat("\n" + strrep("=", 60) + "\n")
cat("✅ ANÁLISE DE DIFERENÇAS CONCLUÍDA!\n")
cat("✅ DIFFERENCE ANALYSIS COMPLETED!\n")
cat(strrep("=", 60) + "\n")
cat("Arquivos gerados:\n")
cat("  • Gráficos individuais: Diferenca_*.png\n")
cat("  • Gráfico combinado: Diferencas_Genes_Combinado.png\n")
cat("  • Tabela resumo: Resumo_Diferencas_Genes.csv\n")
cat(strrep("=", 60) + "\n")

# ==================== ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA COM FDR ====================
# ==================== SIGNATURE CLASSIFICATION WITH FDR ====================

# Português: Avaliar a taxa de falsos descobertas (FDR) da assinatura molecular
# English: Calculate False Discovery Rate (FDR) for the molecular signature

# Genes da assinatura
genes_analise <- c("Tnn", "Nccrp1", "Xlr3b", "Muc4")

# Verificar genes presentes
genes_presentes <- genes_analise[genes_analise %in% unique(z_gene_long$Gene)]

cat("\n" + strrep("=", 70) + "\n")
cat("📊 FDR DA ASSINATURA MOLECULAR\n")
cat(strrep("=", 70) + "\n")
cat("Genes:", paste(genes_presentes, collapse = ", "), "\n")
cat("Classificação: AKI = Doente (Negativo) | MSC = Saudável (Positivo)\n")
cat("Cutoff: Z-score > 0 = Saudável | Z-score < 0 = Doente\n\n")

# Definir grupos
g1 <- genes_presentes[1]  # Tnn
g2 <- genes_presentes[2]  # Nccrp1
g3 <- genes_presentes[3]  # Xlr3b
g4 <- genes_presentes[4]  # Muc4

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
        Classificado = ifelse(Diferenca > 0, "Saudável", "Doente"),
        # Real
        Real = ifelse(Grupo == "MSC", "Saudável", "Doente")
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

for(ass in unique(resultados_classificacao$Assinatura)) {
  
  dados_ass <- resultados_classificacao %>% filter(Assinatura == ass)
  
  # Matriz de confusão
  # Real: Doente (AKI) | Saudável (MSC)
  # Classificado: Doente | Saudável
  
  tp <- sum(dados_ass$Real == "Saudável" & dados_ass$Classificado == "Saudável")  # Verdadeiro Positivo
  fp <- sum(dados_ass$Real == "Doente" & dados_ass$Classificado == "Saudável")     # Falso Positivo
  tn <- sum(dados_ass$Real == "Doente" & dados_ass$Classificado == "Doente")       # Verdadeiro Negativo
  fn <- sum(dados_ass$Real == "Saudável" & dados_ass$Classificado == "Doente")     # Falso Negativo
  
  total_positivos_classificados <- tp + fp
  total_negativos_classificados <- tn + fn
  
  # FDR (False Discovery Rate) = FP / (TP + FP) - proporção de falsos entre os classificados como positivos
  fdr <- ifelse(total_positivos_classificados > 0, fp / total_positivos_classificados, NA)
  
  # FOR (False Omission Rate) = FN / (TN + FN) - proporção de falsos entre os classificados como negativos
  for_rate <- ifelse(total_negativos_classificados > 0, fn / total_negativos_classificados, NA)
  
  # Acurácia
  acuracia <- (tp + tn) / (tp + tn + fp + fn)
  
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

# ==================== ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA COM FDR ====================
# ==================== SIGNATURE CLASSIFICATION WITH FDR ====================

# Português: Avaliar a taxa de falsos descobertas (FDR) da assinatura molecular
# English: Calculate False Discovery Rate (FDR) for the molecular signature

cat("\n" + strrep("=", 80) + "\n")
cat("📊 ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA MOLECULAR COM FDR\n")
cat(strrep("=", 80) + "\n")

# Genes da assinatura
genes_analise <- c("Tnn", "Nccrp1", "Xlr3b", "Muc4")

# Verificar genes presentes
genes_presentes <- genes_analise[genes_analise %in% unique(z_gene_long$Gene)]
genes_ausentes <- genes_analise[!genes_analise %in% unique(z_gene_long$Gene)]

cat("\n🔍 Genes encontrados:", paste(genes_presentes, collapse = ", "), "\n")
if(length(genes_ausentes) > 0) {
  cat("⚠️ Genes NÃO encontrados:", paste(genes_ausentes, collapse = ", "), "\n")
}

cat("\n📋 Classificação:\n")
cat("   AKI = Doente (Negativo) | MSC = Saudável (Positivo)\n")
cat("   Cutoff: Z-score > 0 = Saudável | Z-score < 0 = Doente\n\n")

# Definir grupos
g1 <- genes_presentes[1]  # Tnn
g2 <- genes_presentes[2]  # Nccrp1
g3 <- genes_presentes[3]  # Xlr3b
g4 <- genes_presentes[4]  # Muc4

# ==================== CALCULAR CLASSIFICAÇÃO E FDR POR ASSINATURA ====================

resultados_classificacao <- data.frame()
resultados_fdr <- data.frame()

for(gene_supra in c(g1, g2)) {
  for(gene_infra in c(g3, g4)) {
    
    # Calcular diferença
    diff_data <- z_gene_long %>%
      filter(Gene %in% c(gene_supra, gene_infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(
        Diferenca = !!sym(gene_supra) - !!sym(gene_infra),
        Classificado = ifelse(Diferenca > 0, "Saudável", "Doente"),
        Real = ifelse(Grupo == "MSC", "Saudável", "Doente")
      )
    
    # Adicionar à tabela de classificação
    resultados_classificacao <- rbind(resultados_classificacao, data.frame(
      Assinatura = paste0(gene_supra, " - ", gene_infra),
      Amostra = diff_data$Amostra,
      Real = diff_data$Real,
      Classificado = diff_data$Classificado,
      Diferenca = diff_data$Diferenca
    ))
    
    # Calcular métricas
    tp <- sum(diff_data$Real == "Saudável" & diff_data$Classificado == "Saudável")
    fp <- sum(diff_data$Real == "Doente" & diff_data$Classificado == "Saudável")
    tn <- sum(diff_data$Real == "Doente" & diff_data$Classificado == "Doente")
    fn <- sum(diff_data$Real == "Saudável" & diff_data$Classificado == "Doente")
    
    total_positivos <- tp + fp
    total_negativos <- tn + fn
    
    fdr <- ifelse(total_positivos > 0, fp / total_positivos, NA)
    for_rate <- ifelse(total_negativos > 0, fn / total_negativos, NA)
    acuracia <- (tp + tn) / (tp + tn + fp + fn)
    
    # Armazenar FDR
    resultados_fdr <- rbind(resultados_fdr, data.frame(
      Assinatura = paste0(gene_supra, " - ", gene_infra),
      TP = tp, FP = fp, TN = tn, FN = fn,
      FDR = fdr, FOR = for_rate, Acurácia = acuracia
    ))
    
    # Exibir
    cat("\n🔹", paste0(gene_supra, " - ", gene_infra), "\n")
    cat("   Matriz: TP=", tp, " FP=", fp, " TN=", tn, " FN=", fn, "\n")
    cat("   📈 FDR:", sprintf("%.1f%%", fdr * 100), "\n")
    cat("   ✅ Acurácia:", sprintf("%.1f%%", acuracia * 100), "\n")
  }
}

# ==================== ANÁLISE DE DIFERENÇAS E RANKING ====================
# ==================== DIFFERENCE ANALYSIS AND SIGNATURE RANKING ====================

cat("\n" + strrep("=", 80) + "\n")
cat("📊 RANKING DAS ASSINATURAS\n")
cat(strrep("=", 80) + "\n")

# Calcular métricas de diferença para cada assinatura
resultados_ranking <- data.frame()

for(gene_supra in c(g1, g2)) {
  for(gene_infra in c(g3, g4)) {
    
    # Calcular diferença
    diff_data <- z_gene_long %>%
      filter(Gene %in% c(gene_supra, gene_infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
    
    # Separar grupos
    doente_vals <- diff_data$Diferenca[diff_data$Grupo == "AKI"]
    saudavel_vals <- diff_data$Diferenca[diff_data$Grupo == "MSC"]
    
    if(length(doente_vals) >= 2 && length(saudavel_vals) >= 2) {
      
      # Teste t
      t_test <- t.test(doente_vals, saudavel_vals, var.equal = FALSE)
      
      # Estatísticas
      media_doente <- mean(doente_vals, na.rm = TRUE)
      media_saudavel <- mean(saudavel_vals, na.rm = TRUE)
      var_doente <- var(doente_vals, na.rm = TRUE)
      var_saudavel <- var(saudavel_vals, na.rm = TRUE)
      
      diff_medias <- abs(media_saudavel - media_doente)
      t_stat <- abs(t_test$statistic)
      p_valor <- t_test$p.value
      
      # Cohen's d
      pooled_sd <- sqrt((var_doente + var_saudavel) / 2)
      cohens_d <- diff_medias / pooled_sd
      
      # Overlap index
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

# Juntar com FDR
if(nrow(resultados_ranking) > 0 && nrow(resultados_fdr) > 0) {
  resultados_ranking <- resultados_ranking %>%
    left_join(resultados_fdr %>% select(Assinatura, FDR, Acurácia, TP, FP, TN, FN), by = "Assinatura")
  
  # Criar ranks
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
      )
    )
  
  # Exibir ranking
  cat("\n📊 RANKING FINAL DAS ASSINATURAS:\n")
  cat(strrep("-", 100), "\n")
  
  ranking_exibicao <- resultados_ranking %>%
    select(Rank_Final, Assinatura, T_Statistic, Cohen_s_d, FDR, Acurácia, Score_Combinado, Classificacao) %>%
    mutate(
      T_Statistic = round(T_Statistic, 3),
      Cohen_s_d = round(Cohen_s_d, 3),
      FDR = sprintf("%.1f%%", FDR * 100),
      Acurácia = sprintf("%.1f%%", Acurácia * 100)
    )
  
  print(ranking_exibicao)
  
  # Melhor assinatura
  melhor <- resultados_ranking %>% head(1)
  cat("\n🏆 MELHOR ASSINATURA:\n")
  cat("   ", melhor$Assinatura, "\n")
  cat("   T-statistic:", round(melhor$T_Statistic, 3), "\n")
  cat("   Cohen's d:", round(melhor$Cohen_s_d, 3), "\n")
  cat("   FDR:", sprintf("%.1f%%", melhor$FDR * 100), "\n")
  cat("   Acurácia:", sprintf("%.1f%%", melhor$Acurácia * 100), "\n")
  
  # Salvar resultados
  write.csv(resultados_ranking, "Ranking_Assinaturas_GSE59958.csv", row.names = FALSE)
  cat("\n✅ Ranking salvo: Ranking_Assinaturas_GSE59958.csv\n")
}

# ==================== PLOTS DAS ASSINATURAS COM RANKING ====================
# ==================== SIGNATURE PLOTS WITH RANKING ====================

cat("\n" + strrep("=", 80) + "\n")
cat("📊 PLOTS DAS ASSINATURAS COM INFORMAÇÕES DO RANKING\n")
cat(strrep("=", 80) + "\n")

if(exists("resultados_ranking") && nrow(resultados_ranking) > 0) {
  
  # Função para plotar assinatura
  plot_signature <- function(gene_supra, gene_infra, rank_info) {
    
    diff_plot_data <- z_gene_long %>%
      filter(Gene %in% c(gene_supra, gene_infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
    
    # Criar subtítulo com informações
    subtitulo <- paste0(
      "Rank #", rank_info$Rank_Final,
      " | FDR: ", sprintf("%.1f%%", rank_info$FDR * 100),
      " | Acurácia: ", sprintf("%.1f%%", rank_info$Acurácia * 100),
      " | Cohen's d: ", round(rank_info$Cohen_s_d, 2)
    )
    
    ggplot(diff_plot_data, aes(x = Grupo, y = Diferenca, color = Grupo, shape = Grupo)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
      geom_jitter(width = 0.2, height = 0, size = 4, alpha = 0.8) +
      stat_summary(fun = mean, geom = "point", size = 6, shape = 18, color = "black", alpha = 0.9) +
      scale_color_manual(values = c("AKI" = "deepskyblue", "MSC" = "violetred")) +
      scale_shape_manual(values = c("AKI" = 16, "MSC" = 17)) +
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
        plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
        plot.subtitle = element_text(hjust = 0.5, size = 9, color = "gray30"),
        legend.position = "bottom",
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 11, face = "bold")
      )
  }
  
  # Gerar plots para todas as assinaturas
  signature_plots <- list()
  
  for(i in 1:nrow(resultados_ranking)) {
    rank_info <- resultados_ranking[i, ]
    p <- plot_signature(rank_info$Gene_Supra, rank_info$Gene_Infra, rank_info)
    signature_plots[[i]] <- p
    
    ggsave(paste0("Signature_Rank", i, "_", rank_info$Gene_Supra, "_vs_", rank_info$Gene_Infra, "_GSE59958.png"),
           p, width = 7, height = 6, dpi = 300)
  }
  
  # Grid com as 4 assinaturas
  if(length(signature_plots) >= 4) {
    library(patchwork)
    grid_4 <- (signature_plots[[1]] + signature_plots[[2]]) /
      (signature_plots[[3]] + signature_plots[[4]]) +
      plot_annotation(
        title = "Top 4 Assinaturas - GSE59958",
        subtitle = "Ranking baseado em T-statistic, Cohen's d, FDR, Acurácia e Overlap",
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
        )
      )
    
    print(grid_4)
    ggsave("Top4_Signatures_GSE59958.png", grid_4, width = 14, height = 10, dpi = 300)
    cat("✅ Grid das top 4 assinaturas salvo: Top4_Signatures_GSE59958.png\n")
  }
  
  # Tabela resumo
  tabela_resumo <- resultados_ranking %>%
    select(Rank = Rank_Final, Assinatura, Cohen_s_d, FDR, Acurácia, TP, FP, TN, FN) %>%
    mutate(
      Cohen_s_d = round(Cohen_s_d, 3),
      FDR = sprintf("%.1f%%", FDR * 100),
      Acurácia = sprintf("%.1f%%", Acurácia * 100)
    )
  
  cat("\n📊 TABELA RESUMO DAS ASSINATURAS:\n")
  print(tabela_resumo)
  write.csv(tabela_resumo, "Resumo_Assinaturas_GSE59958.csv", row.names = FALSE)
  
}

cat("\n" + strrep("=", 80) + "\n")
cat("✅ ANÁLISE DE CLASSIFICAÇÃO E RANKING CONCLUÍDA!\n")
cat(strrep("=", 80) + "\n")


######### ADAPTAÇÃO DA ASSINATURA 

# ==================== ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA COM FDR ====================
# ==================== SIGNATURE CLASSIFICATION WITH FDR ====================

# Português: Avaliar a taxa de falsos descobertas (FDR) da assinatura molecular
# English: Calculate False Discovery Rate (FDR) for the molecular signature

cat("\n" + strrep("=", 80) + "\n")
cat("📊 ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA MOLECULAR COM FDR\n")
cat(strrep("=", 80) + "\n")

# ==================== IDENTIFICAR GENES SUPRA E INFRA DO VOLCANO PLOT ====================

# Usar os genes destacados do volcano plot (highlighted_genes)
# highlighted_genes já foi criado na seção do volcano plot
if(exists("highlighted_genes") && nrow(highlighted_genes) > 0) {
  
  # Separar SUPRA (log2FoldChange > 0) e INFRA (log2FoldChange < 0)
  genes_supra <- highlighted_genes %>% filter(log2FoldChange > 0) %>% pull(SYMBOL)
  genes_infra <- highlighted_genes %>% filter(log2FoldChange < 0) %>% pull(SYMBOL)
  
  cat("\n🔍 GENES SUPRA (LFC positivo):", paste(genes_supra, collapse = ", "), "\n")
  cat("🔍 GENES INFRA (LFC negativo):", paste(genes_infra, collapse = ", "), "\n")
  cat("📊 Total de genes SUPRA:", length(genes_supra), "\n")
  cat("📊 Total de genes INFRA:", length(genes_infra), "\n")
  
} else {
  # Fallback: usar os genes originais se highlighted_genes não existir
  cat("⚠️ highlighted_genes não encontrado. Usando genes padrão.\n")
  genes_supra <- c("Tnn", "Nccrp1")
  genes_infra <- c("Xlr3b", "Muc4")
}

# Verificar genes presentes no z_gene_long
genes_supra_presentes <- genes_supra[genes_supra %in% unique(z_gene_long$Gene)]
genes_infra_presentes <- genes_infra[genes_infra %in% unique(z_gene_long$Gene)]

cat("\n✅ GENES SUPRA encontrados:", paste(genes_supra_presentes, collapse = ", "), "\n")
cat("✅ GENES INFRA encontrados:", paste(genes_infra_presentes, collapse = ", "), "\n")
cat("📊 Total combinações:", length(genes_supra_presentes) * length(genes_infra_presentes), "\n\n")

cat("📋 Classificação:\n")
cat("   AKI = Doente (Negativo) | MSC = Saudável (Positivo)\n")
cat("   Cutoff: Z-score > 0 = Saudável | Z-score < 0 = Doente\n\n")

# ==================== CALCULAR CLASSIFICAÇÃO E FDR POR ASSINATURA ====================

resultados_classificacao <- data.frame()
resultados_fdr <- data.frame()

for(gene_supra in genes_supra_presentes) {
  for(gene_infra in genes_infra_presentes) {
    
    # Calcular diferença
    diff_data <- z_gene_long %>%
      filter(Gene %in% c(gene_supra, gene_infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(
        Diferenca = !!sym(gene_supra) - !!sym(gene_infra),
        Classificado = ifelse(Diferenca > 0, "Saudável", "Doente"),
        Real = ifelse(Grupo == "MSC", "Saudável", "Doente")
      )
    
    # Adicionar à tabela de classificação
    resultados_classificacao <- rbind(resultados_classificacao, data.frame(
      Assinatura = paste0(gene_supra, " - ", gene_infra),
      Amostra = diff_data$Amostra,
      Real = diff_data$Real,
      Classificado = diff_data$Classificado,
      Diferenca = diff_data$Diferenca
    ))
    
    # Calcular métricas
    tp <- sum(diff_data$Real == "Saudável" & diff_data$Classificado == "Saudável")
    fp <- sum(diff_data$Real == "Doente" & diff_data$Classificado == "Saudável")
    tn <- sum(diff_data$Real == "Doente" & diff_data$Classificado == "Doente")
    fn <- sum(diff_data$Real == "Saudável" & diff_data$Classificado == "Doente")
    
    total_positivos <- tp + fp
    total_negativos <- tn + fn
    
    fdr <- ifelse(total_positivos > 0, fp / total_positivos, NA)
    for_rate <- ifelse(total_negativos > 0, fn / total_negativos, NA)
    acuracia <- (tp + tn) / (tp + tn + fp + fn)
    
    # Armazenar FDR
    resultados_fdr <- rbind(resultados_fdr, data.frame(
      Assinatura = paste0(gene_supra, " - ", gene_infra),
      TP = tp, FP = fp, TN = tn, FN = fn,
      FDR = fdr, FOR = for_rate, Acurácia = acuracia
    ))
    
    # Exibir
    cat("🔹", paste0(gene_supra, " - ", gene_infra), "\n")
    cat("   Matriz: TP=", tp, " FP=", fp, " TN=", tn, " FN=", fn, "\n")
    cat("   📈 FDR:", sprintf("%.1f%%", fdr * 100), "\n")
    cat("   ✅ Acurácia:", sprintf("%.1f%%", acuracia * 100), "\n\n")
  }
}

# ==================== ANÁLISE DE DIFERENÇAS E RANKING ====================
# ==================== DIFFERENCE ANALYSIS AND SIGNATURE RANKING ====================

cat("\n" + strrep("=", 80) + "\n")
cat("📊 RANKING DAS ASSINATURAS\n")
cat(strrep("=", 80) + "\n")

# Calcular métricas de diferença para cada assinatura
resultados_ranking <- data.frame()

for(gene_supra in genes_supra_presentes) {
  for(gene_infra in genes_infra_presentes) {
    
    # Calcular diferença
    diff_data <- z_gene_long %>%
      filter(Gene %in% c(gene_supra, gene_infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
    
    # Separar grupos
    doente_vals <- diff_data$Diferenca[diff_data$Grupo == "AKI"]
    saudavel_vals <- diff_data$Diferenca[diff_data$Grupo == "MSC"]
    
    if(length(doente_vals) >= 2 && length(saudavel_vals) >= 2) {
      
      # Teste t
      t_test <- t.test(doente_vals, saudavel_vals, var.equal = FALSE)
      
      # Estatísticas
      media_doente <- mean(doente_vals, na.rm = TRUE)
      media_saudavel <- mean(saudavel_vals, na.rm = TRUE)
      var_doente <- var(doente_vals, na.rm = TRUE)
      var_saudavel <- var(saudavel_vals, na.rm = TRUE)
      
      diff_medias <- abs(media_saudavel - media_doente)
      t_stat <- abs(t_test$statistic)
      p_valor <- t_test$p.value
      
      # Cohen's d
      pooled_sd <- sqrt((var_doente + var_saudavel) / 2)
      cohens_d <- diff_medias / pooled_sd
      
      # Overlap index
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

# Juntar com FDR
if(nrow(resultados_ranking) > 0 && nrow(resultados_fdr) > 0) {
  resultados_ranking <- resultados_ranking %>%
    left_join(resultados_fdr %>% select(Assinatura, FDR, Acurácia, TP, FP, TN, FN), by = "Assinatura")
  
  # Criar ranks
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
        Rank_Final <= 3 ~ "Excelente",
        Rank_Final <= 6 ~ "Muito Boa",
        Rank_Final <= 9 ~ "Boa",
        TRUE ~ "Moderada"
      )
    )
  
  # Exibir ranking
  cat("\n📊 RANKING FINAL DAS ASSINATURAS:\n")
  cat(strrep("-", 100), "\n")
  
  ranking_exibicao <- resultados_ranking %>%
    select(Rank_Final, Assinatura, T_Statistic, Cohen_s_d, FDR, Acurácia, Score_Combinado, Classificacao) %>%
    mutate(
      T_Statistic = round(T_Statistic, 3),
      Cohen_s_d = round(Cohen_s_d, 3),
      FDR = sprintf("%.1f%%", FDR * 100),
      Acurácia = sprintf("%.1f%%", Acurácia * 100)
    )
  
  print(ranking_exibicao)
  
  # Melhor assinatura
  melhor <- resultados_ranking %>% head(1)
  cat("\n🏆 MELHOR ASSINATURA:\n")
  cat("   ", melhor$Assinatura, "\n")
  cat("   T-statistic:", round(melhor$T_Statistic, 3), "\n")
  cat("   Cohen's d:", round(melhor$Cohen_s_d, 3), "\n")
  cat("   FDR:", sprintf("%.1f%%", melhor$FDR * 100), "\n")
  cat("   Acurácia:", sprintf("%.1f%%", melhor$Acurácia * 100), "\n")
  
  # Salvar resultados
  write.csv(resultados_ranking, "Ranking_Assinaturas_GSE59958.csv", row.names = FALSE)
  cat("\n✅ Ranking salvo: Ranking_Assinaturas_GSE59958.csv\n")
}

# ==================== PLOTS DAS ASSINATURAS COM RANKING ====================
# ==================== SIGNATURE PLOTS WITH RANKING ====================

cat("\n" + strrep("=", 80) + "\n")
cat("📊 PLOTS DAS ASSINATURAS COM INFORMAÇÕES DO RANKING\n")
cat(strrep("=", 80) + "\n")

if(exists("resultados_ranking") && nrow(resultados_ranking) > 0) {
  
  # Função para plotar assinatura
  plot_signature <- function(gene_supra, gene_infra, rank_info) {
    
    diff_plot_data <- z_gene_long %>%
      filter(Gene %in% c(gene_supra, gene_infra)) %>%
      select(Amostra, Gene, Zscore, Grupo) %>%
      pivot_wider(names_from = Gene, values_from = Zscore) %>%
      mutate(Diferenca = !!sym(gene_supra) - !!sym(gene_infra))
    
    # Criar subtítulo com informações
    subtitulo <- paste0(
      "Rank #", rank_info$Rank_Final,
      " | FDR: ", sprintf("%.1f%%", rank_info$FDR * 100),
      " | Acurácia: ", sprintf("%.1f%%", rank_info$Acurácia * 100),
      " | Cohen's d: ", round(rank_info$Cohen_s_d, 2)
    )
    
    ggplot(diff_plot_data, aes(x = Grupo, y = Diferenca, color = Grupo, shape = Grupo)) +
      geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
      geom_jitter(width = 0.2, height = 0, size = 4, alpha = 0.8) +
      scale_color_manual(values = c("AKI" = "deepskyblue", "MSC" = "violetred")) +
      scale_shape_manual(values = c("AKI" = 16, "MSC" = 17)) +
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
    ggsave(paste0("Signature_Rank", i, "_", rank_info$Gene_Supra, "_vs_", rank_info$Gene_Infra, "_GSE59958.png"),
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
        title = paste0("Assinaturas GSE59958 - Grid ", g, " (Ranks ", idx_start, "-", idx_end, ")"),
        subtitle = "Ranking baseado em T-statistic, Cohen's d, FDR, Acurácia e Overlap",
        theme = theme(
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
          plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
        )
      )
    
    # Salvar grid
    nome_arquivo <- paste0("Signatures_Grid", g, "_GSE59958.png")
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
      Acurácia = sprintf("%.1f%%", Acurácia * 100)
    )
  
  cat("\n📊 TABELA RESUMO DAS TOP 10 ASSINATURAS:\n")
  print(tabela_resumo)
  write.csv(tabela_resumo, "Resumo_Assinaturas_GSE59958.csv", row.names = FALSE)
  
}

cat("\n" + strrep("=", 80) + "\n")
cat("✅ ANÁLISE DE CLASSIFICAÇÃO E RANKING CONCLUÍDA!\n")
cat(strrep("=", 80) + "\n")