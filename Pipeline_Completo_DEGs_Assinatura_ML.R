# ======================================================================
# PIPELINE INTEGRADO — ANÁLISE DE DEGs RENAIS
# Interseção + Z-score + Estatísticas da Assinatura + Machine Learning
#
# Projeto: Davi de Mattos Ribeiro Lima | UNIFESP Nefrologia
# Orientador: Prof. Dr. Danilo Candido de Almeida
#
# FLUXO:
#   PARTE 1 — Carregamento e interseção dos DEGs (4 datasets)
#   PARTE 2 — Visualização (Venn, scatter, linhas, barras, heatmap)
#   PARTE 3 — Z-score por gene (dados VST)
#   PARTE 4 — Estatísticas robustas da assinatura
#              (p-valor, Cohen's d, Hedges' g, AUC, FDR, IC 95%)
#   PARTE 5 — Machine Learning: LASSO + ElasticNet + Random Forest
#              (demonstra que assinatura conjunta é inadequada)
#   PARTE 6 — Exportação unificada
# ======================================================================


# ======================================================================
# 0. PACOTES
# ======================================================================
pkgs_cran <- c(
  "dplyr", "tidyr", "tibble", "ggplot2", "ggrepel", "ggpubr",
  "openxlsx", "pheatmap", "reshape2",
  "effsize", "pROC",
  "glmnet", "caret", "randomForest"
)
pkgs_bioc <- c("ggVennDiagram")

instalar <- function(p, bioc = FALSE) {
  if (!requireNamespace(p, quietly = TRUE)) {
    if (bioc) {
      if (!requireNamespace("BiocManager", quietly = TRUE))
        install.packages("BiocManager")
      BiocManager::install(p, ask = FALSE)
    } else {
      install.packages(p)
    }
  }
}
invisible(lapply(pkgs_cran, instalar))
invisible(lapply(pkgs_bioc, instalar, bioc = TRUE))
invisible(lapply(c(pkgs_cran, pkgs_bioc), library, character.only = TRUE))


# ======================================================================
# PARTE 1 — CARREGAMENTO E INTERSEÇÃO DOS DEGs
# ======================================================================

# ----------------------------------------------------------------------
# 1.1 Carregar os 4 datasets (AJUSTE OS CAMINHOS)
# ----------------------------------------------------------------------
GSE1 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE1/GSE1DEG_LFC1.25.csv")
GSE2 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE3/GSE3DEG_LFC1.25.csv")
GSE3 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE5/GSE4DEG_LFC1.25.csv")
GSE4 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE6/GSE6DEG_LFC1.25.csv")

GSE1$Dataset <- "GSE1"
GSE2$Dataset <- "GSE2"
GSE3$Dataset <- "GSE3"
GSE4$Dataset <- "GSE4"

all_data <- bind_rows(GSE1, GSE2, GSE3, GSE4)

# ----------------------------------------------------------------------
# 1.2 Listas de genes por dataset
# ----------------------------------------------------------------------
genes_list <- list(
  GSE1 = unique(GSE1$SYMBOL),
  GSE2 = unique(GSE2$SYMBOL),
  GSE3 = unique(GSE3$SYMBOL),
  GSE4 = unique(GSE4$SYMBOL)
)

# ----------------------------------------------------------------------
# 1.3 Calcular todas as interseções
# ----------------------------------------------------------------------
unicos <- list()
for (nome in names(genes_list)) {
  outros <- setdiff(names(genes_list), nome)
  unicos[[nome]] <- setdiff(genes_list[[nome]], unlist(genes_list[outros]))
}

intersecoes2 <- list()
pares <- combn(names(genes_list), 2, simplify = FALSE)
for (par in pares) {
  nome <- paste(par, collapse = "_")
  outros <- setdiff(names(genes_list), par)
  intersecoes2[[nome]] <- intersect(genes_list[[par[1]]], genes_list[[par[2]]]) %>%
    setdiff(unlist(genes_list[outros]))
}

intersecoes3 <- list()
trios <- combn(names(genes_list), 3, simplify = FALSE)
for (trio in trios) {
  nome <- paste(trio, collapse = "_")
  restante <- setdiff(names(genes_list), trio)
  intersecoes3[[nome]] <- Reduce(intersect, genes_list[trio]) %>%
    setdiff(unlist(genes_list[restante]))
}

todos_4 <- Reduce(intersect, genes_list)

# ----------------------------------------------------------------------
# 1.4 Tabela master de interseções
# ----------------------------------------------------------------------
master_table <- data.frame()

for (nome in names(unicos)) {
  if (length(unicos[[nome]]) > 0)
    master_table <- bind_rows(master_table, data.frame(
      SYMBOL = unicos[[nome]], Overlap_Group = paste0(nome, "_unique"),
      Present_In = nome))
}
for (nome in names(intersecoes2)) {
  if (length(intersecoes2[[nome]]) > 0)
    master_table <- bind_rows(master_table, data.frame(
      SYMBOL = intersecoes2[[nome]], Overlap_Group = nome,
      Present_In = gsub("_", "+", nome)))
}
for (nome in names(intersecoes3)) {
  if (length(intersecoes3[[nome]]) > 0)
    master_table <- bind_rows(master_table, data.frame(
      SYMBOL = intersecoes3[[nome]], Overlap_Group = paste0(nome, "_only"),
      Present_In = gsub("_", "+", nome)))
}
if (length(todos_4) > 0)
  master_table <- bind_rows(master_table, data.frame(
    SYMBOL = todos_4, Overlap_Group = "All_Four",
    Present_In = "GSE1+GSE2+GSE3+GSE4"))

# ----------------------------------------------------------------------
# 1.5 Adicionar dados de expressão à tabela master
# ----------------------------------------------------------------------
final_table <- master_table %>%
  left_join(
    all_data %>%
      dplyr::select(SYMBOL, Dataset, log2FoldChange, pvalue, padj) %>%
      pivot_wider(names_from = Dataset,
                  values_from = c(log2FoldChange, pvalue, padj),
                  names_sep = "_"),
    by = "SYMBOL"
  ) %>%
  arrange(Overlap_Group, SYMBOL)

# ----------------------------------------------------------------------
# 1.6 Resumo estatístico
# ----------------------------------------------------------------------
resumo <- final_table %>%
  group_by(Overlap_Group) %>%
  summarise(Genes = n(), .groups = "drop") %>%
  mutate(Descricao = case_when(
    Overlap_Group == "All_Four"          ~ "Presente em todos os 4 datasets",
    grepl("_unique", Overlap_Group)      ~ paste0("Apenas no ", gsub("_unique", "", Overlap_Group)),
    grepl("_only",   Overlap_Group)      ~ paste0("Apenas nos ",
                                             gsub("_", " e ", gsub("_only", "", Overlap_Group))),
    TRUE                                 ~ paste0("Presente em ",
                                             gsub("_", " e ", Overlap_Group))
  ))

cat("\n=== RESUMO DA INTERSEÇÃO ===\n")
print(resumo)


# ======================================================================
# PARTE 2 — VISUALIZAÇÃO: VENN, SCATTER, LINHAS
# ======================================================================

# ----------------------------------------------------------------------
# 2.1 Diagrama de Venn
# ----------------------------------------------------------------------
venn_plot <- ggVennDiagram(genes_list, label_alpha = 0, edge_size = 0.8, set_size = 4) +
  scale_fill_gradient(low = "white", high = "red") +
  labs(title = "Sobreposição de DEGs entre 4 Datasets") +
  theme(legend.position = "none")
ggsave("VennDiagram_4_DEGs.png", venn_plot, width = 8, height = 7, dpi = 300)

# ----------------------------------------------------------------------
# 2.2 Médias por gene (para genes em ≥ 2 datasets)
# ----------------------------------------------------------------------
medias_genes <- all_data %>%
  group_by(SYMBOL) %>%
  summarise(
    n_datasets       = n_distinct(Dataset),
    media_abs_log2fc = mean(abs(log2FoldChange), na.rm = TRUE),
    media_padj       = mean(padj, na.rm = TRUE),
    neg_log10_padj   = -log10(max(mean(padj, na.rm = TRUE), 1e-100)),
    .groups          = "drop"
  ) %>%
  filter(!is.na(media_abs_log2fc), !is.na(media_padj), is.finite(neg_log10_padj),
         n_datasets >= 2) %>%
  mutate(
    Categoria = factor(case_when(
      n_datasets == 2 ~ "2 datasets",
      n_datasets == 3 ~ "3 datasets",
      n_datasets == 4 ~ "4 datasets"
    ), levels = c("2 datasets", "3 datasets", "4 datasets")),
    destaque = media_abs_log2fc > 4
  )

genes_destaque_df <- medias_genes %>% filter(destaque)
genes_destaque    <- genes_destaque_df$SYMBOL

x_max <- max(medias_genes$media_abs_log2fc, na.rm = TRUE)
y_max <- max(medias_genes$neg_log10_padj,   na.rm = TRUE)

cat(sprintf("\nGenes em ≥2 datasets: %d | Com |Log2FC| > 4: %d\n",
    nrow(medias_genes), length(genes_destaque)))

# ----------------------------------------------------------------------
# 2.3 Scatter plot (genes em ≥ 2 datasets, destaque |LFC| > 4)
# ----------------------------------------------------------------------
cores_custom <- c("2 datasets" = "#1f78b4", "3 datasets" = "#33a02c",
                  "4 datasets" = "#e31a23", "Outros genes" = "gray70")

medias_genes$Categoria_com_destaque <- ifelse(
  medias_genes$SYMBOL %in% genes_destaque,
  as.character(medias_genes$Categoria), "Outros genes")

scatter_fc4 <- ggplot(medias_genes, aes(x = media_abs_log2fc, y = neg_log10_padj)) +
  geom_point(aes(color = Categoria_com_destaque), size = 2.5, alpha = 0.6) +
  geom_text_repel(data = genes_destaque_df,
                  aes(label = SYMBOL, color = Categoria),
                  size = 4, fontface = "bold", box.padding = 0.4,
                  max.overlaps = 30, force = 4) +
  geom_vline(xintercept = 4, linetype = "dashed", color = "darkorange", linewidth = 0.8) +
  geom_vline(xintercept = 1, linetype = "dotted", color = "gray50", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "gray50", linewidth = 0.5) +
  annotate("text", x = 4.2, y = y_max * 0.95, label = "|Log2FC| = 4",
           color = "darkorange", size = 4, fontface = "bold", hjust = 0) +
  scale_color_manual(values = cores_custom, name = "Número de Datasets",
                     breaks = c("2 datasets", "3 datasets", "4 datasets"), drop = FALSE) +
  scale_x_continuous(limits = c(0, x_max * 1.05)) +
  scale_y_continuous(limits = c(0, y_max * 1.05)) +
  labs(title    = "Genes Diferencialmente Expressos — Análise Integrada",
       subtitle = paste0("Genes em ≥2 datasets | Destaque |Log2FC| > 4 (", length(genes_destaque), " genes)"),
       x = "Média do |Log2 Fold Change|",
       y = "-log10(Média do p-valor ajustado)") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
        plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
        legend.position = "top")

ggsave("Scatter_Genes_Multiplos_FC4.png", scatter_fc4, width = 14, height = 10, dpi = 300)

# ----------------------------------------------------------------------
# 2.4 Perfil de expressão (gráfico de linhas) — genes destaque
# ----------------------------------------------------------------------
dados_linhas <- bind_rows(
  GSE1 %>% filter(SYMBOL %in% genes_destaque) %>%
    select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE1"),
  GSE2 %>% filter(SYMBOL %in% genes_destaque) %>%
    select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE2"),
  GSE3 %>% filter(SYMBOL %in% genes_destaque) %>%
    select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE3"),
  GSE4 %>% filter(SYMBOL %in% genes_destaque) %>%
    select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE4")
)

plot_linhas <- ggplot(dados_linhas, aes(x = Dataset, y = log2FoldChange,
                                         color = SYMBOL, group = SYMBOL)) +
  geom_line(linewidth = 1.2, alpha = 0.8) +
  geom_point(size = 3.5, alpha = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  labs(title    = "Perfil de Expressão — Genes em Destaque",
       subtitle = paste0("Genes com |Log2FC| médio > 4 | n = ", length(genes_destaque)),
       x = "Dataset", y = "Log2 Fold Change", color = "Gene") +
  scale_color_brewer(palette = "Set1") +
  theme_classic(base_size = 12) +
  theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
        legend.position = "right")
ggsave("Plot_Linhas_Genes_Destaque.png", plot_linhas, width = 12, height = 8, dpi = 300)

# Facetado por gene
plot_linhas_facet <- plot_linhas +
  aes(group = 1) +
  facet_wrap(~SYMBOL, scales = "free_y", ncol = 2) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_rect(fill = "lightgray"),
        strip.text = element_text(face = "bold"))
ggsave("Plot_Linhas_Facetado.png", plot_linhas_facet, width = 14, height = 10, dpi = 300)

# Heatmap log2FC por dataset
heatmap_lfc <- dados_linhas %>%
  select(SYMBOL, Dataset, log2FoldChange) %>%
  pivot_wider(names_from = Dataset, values_from = log2FoldChange) %>%
  column_to_rownames("SYMBOL")
heatmap_lfc[is.na(heatmap_lfc)] <- 0

png("Heatmap_Log2FC_Genes_Destaque.png", width = 10, height = 8, units = "in", res = 300)
pheatmap(heatmap_lfc, main = "Heatmap — Log2FC dos Genes em Destaque",
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
         display_numbers = TRUE, number_format = "%.2f",
         cluster_cols = FALSE, border_color = "gray80",
         cellwidth = 50, cellheight = 30)
dev.off()

cat("✅ Parte 2 concluída — visualizações salvas.\n")


# ======================================================================
# PARTE 3 — Z-SCORE POR GENE (DADOS VST)
# ======================================================================

# ----------------------------------------------------------------------
# 3.1 Carregar arquivos VST (AJUSTE OS CAMINHOS)
# ----------------------------------------------------------------------
carregar_vst <- function(caminho, nome) {
  dados <- read.csv(caminho, stringsAsFactors = FALSE, check.names = FALSE)
  symbols <- dados[[2]]
  validos <- !is.na(symbols) & symbols != "" & trimws(symbols) != "" & !duplicated(symbols)
  dados   <- dados[validos, ]
  symbols <- symbols[validos]
  col_amostras <- 3:(ncol(dados) - 1)
  dados_num    <- as.data.frame(lapply(dados[, col_amostras, drop = FALSE], as.numeric))
  rownames(dados_num) <- symbols
  cat("✅", nome, "—", nrow(dados_num), "genes,", ncol(dados_num), "amostras\n")
  return(dados_num)
}

cat("\n=== CARREGANDO ARQUIVOS VST ===\n")
vst_gse1 <- carregar_vst("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE1/GSE1Expressao_Transformada_VST.csv",  "GSE1")
vst_gse2 <- carregar_vst("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE3/GSE3Expressao_Transformada_VST.csv",  "GSE2")
vst_gse3 <- carregar_vst("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE5/GSE299500_Results/GSE299500_VST_Normalized_Expression.csv", "GSE3")
vst_gse4 <- carregar_vst("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE6/GSE262787_Expressao_Transformada_VST.csv", "GSE4")

# ----------------------------------------------------------------------
# 3.2 Calcular z-score por gene (z = (x - média_gene) / DP_gene)
# ----------------------------------------------------------------------
zscore_por_gene <- function(df) {
  m  <- as.matrix(df)
  mu <- rowMeans(m, na.rm = TRUE)
  sg <- apply(m, 1, sd, na.rm = TRUE)
  sg[sg == 0] <- 1
  as.data.frame((m - mu) / sg)
}

cat("\n=== CALCULANDO Z-SCORES ===\n")
z_gse1 <- zscore_por_gene(vst_gse1)
z_gse2 <- zscore_por_gene(vst_gse2)
z_gse3 <- zscore_por_gene(vst_gse3)
z_gse4 <- zscore_por_gene(vst_gse4)
cat("✅ Z-scores calculados.\n")

# ----------------------------------------------------------------------
# 3.3 Definir grupos de cada dataset
# AJUSTE conforme os grupos reais de cada GSE
# ----------------------------------------------------------------------
# GSE1: IRA vs MSC
grupos_gse1 <- c("AKI", "AKI", "MSC", "MSC")
# GSE2: ND (Nefropatia Diabética) — sem MSC neste dataset
grupos_gse2 <- c("ND", "ND", "ND", "ND")
# GSE3: DRC vs MSC
grupos_gse3 <- c("DRC", "DRC", "MSC", "MSC")
# GSE4: IRA (uIRI) vs MSC
grupos_gse4 <- c("AKI", "AKI", "AKI", "MSC", "MSC", "MSC")

# Função para preparar long-format dos z-scores dos genes destaque
preparar_zscore_long <- function(z_df, grupos, dataset_nome, genes_alvo) {
  genes_ok <- genes_alvo[genes_alvo %in% rownames(z_df)]
  if (length(genes_ok) == 0) return(NULL)
  
  z_df[genes_ok, , drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("Gene") %>%
    pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
    mutate(
      Dataset = dataset_nome,
      Grupo   = grupos[match(Amostra, colnames(z_df))],
      Grupo_Unificado = ifelse(Grupo == "MSC", "MSC", "Doença Renal")
    )
}

dados_conjuntos <- bind_rows(
  preparar_zscore_long(z_gse1, grupos_gse1, "GSE1", genes_destaque),
  preparar_zscore_long(z_gse2, grupos_gse2, "GSE2", genes_destaque),
  preparar_zscore_long(z_gse3, grupos_gse3, "GSE3", genes_destaque),
  preparar_zscore_long(z_gse4, grupos_gse4, "GSE4", genes_destaque)
)

cat(sprintf("Observações no dados_conjuntos: %d | Genes: %d | Grupos: %s\n",
    nrow(dados_conjuntos),
    n_distinct(dados_conjuntos$Gene),
    paste(unique(dados_conjuntos$Grupo_Unificado), collapse = ", ")))

# ----------------------------------------------------------------------
# 3.4 Scatter plot Z-score (gráfico original do script)
# ----------------------------------------------------------------------
genes_selecionados <- genes_destaque

dados_scatter <- dados_conjuntos %>%
  mutate(
    Posicao_X = case_when(
      Grupo_Unificado == "Doença Renal" ~ as.numeric(factor(Gene, levels = genes_selecionados)) - 0.2,
      TRUE                              ~ as.numeric(factor(Gene, levels = genes_selecionados)) + 0.2
    )
  )

scatterplot_zscore <- ggplot(dados_scatter, aes(x = Posicao_X, y = Zscore,
                                                 color = Grupo_Unificado,
                                                 shape = Grupo_Unificado)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_jitter(width = 0.05, height = 0, size = 3, alpha = 0.8) +
  geom_vline(xintercept = seq(1.5, length(genes_selecionados), 1),
             linetype = "dotted", color = "gray80", alpha = 0.5) +
  scale_color_manual(values = c("MSC" = "red", "Doença Renal" = "blue")) +
  scale_shape_manual(values = c("MSC" = 17, "Doença Renal" = 16)) +
  scale_x_continuous(breaks = seq_along(genes_selecionados),
                     labels = genes_selecionados, name = NULL) +
  labs(y = "Z-score de Expressão", color = "Grupo", shape = "Grupo") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, color = "black"),
        legend.position = "right")

ggsave("Zscore_Doenca_Renal_vs_MSC.png", scatterplot_zscore, width = 12, height = 7, dpi = 300)
cat("✅ Parte 3 concluída — z-scores e gráfico scatter salvos.\n")


# ======================================================================
# PARTE 4 — ESTATÍSTICAS ROBUSTAS DA ASSINATURA
# ======================================================================
# Para cada gene: t de Welch, Wilcoxon, Cohen's d, Hedges' g, AUC, FDR
# Para o score agregado (Σ z-score): estatísticas do conjunto
# ======================================================================

cat("\n======================================================================\n")
cat("  PARTE 4 — ESTATÍSTICAS DA ASSINATURA\n")
cat("======================================================================\n")

# ----------------------------------------------------------------------
# 4.1 Estatísticas por gene
# ----------------------------------------------------------------------
calcular_stats_gene <- function(gene_alvo, dados) {
  sub    <- dados %>% filter(Gene == gene_alvo)
  doenca <- sub$Zscore[sub$Grupo_Unificado == "Doença Renal"]
  msc    <- sub$Zscore[sub$Grupo_Unificado == "MSC"]
  if (length(doenca) < 3 | length(msc) < 3) return(NULL)
  
  tt      <- t.test(doenca, msc, var.equal = FALSE)
  wt      <- wilcox.test(doenca, msc, exact = FALSE)
  cd      <- cohen.d(doenca, msc, hedges.correction = FALSE, conf.level = 0.95)
  hg      <- cohen.d(doenca, msc, hedges.correction = TRUE)
  roc_obj <- roc(c(rep(1, length(doenca)), rep(0, length(msc))),
                 c(doenca, msc), quiet = TRUE)
  auc_ci  <- ci.auc(roc_obj, conf.level = 0.95)
  
  data.frame(
    Gene             = gene_alvo,
    n_doenca         = length(doenca),
    n_msc            = length(msc),
    media_doenca     = mean(doenca),
    dp_doenca        = sd(doenca),
    media_msc        = mean(msc),
    dp_msc           = sd(msc),
    delta_z          = mean(doenca) - mean(msc),
    t_statistic      = as.numeric(tt$statistic),
    df               = as.numeric(tt$parameter),
    p_ttest          = tt$p.value,
    CI95_low         = tt$conf.int[1],
    CI95_high        = tt$conf.int[2],
    cohens_d         = as.numeric(cd$estimate),
    cohens_d_CI_low  = cd$conf.int[1],
    cohens_d_CI_high = cd$conf.int[2],
    hedges_g         = as.numeric(hg$estimate),
    W_statistic      = as.numeric(wt$statistic),
    p_wilcox         = wt$p.value,
    AUC              = as.numeric(auc(roc_obj)),
    AUC_CI95_low     = as.numeric(auc_ci[1]),
    AUC_CI95_high    = as.numeric(auc_ci[3]),
    stringsAsFactors = FALSE
  )
}

resultados_genes <- bind_rows(lapply(genes_destaque, calcular_stats_gene,
                                     dados = dados_conjuntos))

# FDR sobre todos os genes em conjunto
resultados_genes <- resultados_genes %>%
  mutate(
    FDR_BH         = p.adjust(p_ttest,  method = "BH"),
    FDR_Bonf       = p.adjust(p_ttest,  method = "bonferroni"),
    FDR_wilcox_BH  = p.adjust(p_wilcox, method = "BH"),
    sig            = case_when(FDR_BH < 0.001 ~ "***",
                               FDR_BH < 0.01  ~ "**",
                               FDR_BH < 0.05  ~ "*",
                               TRUE           ~ "ns"),
    magnitude      = case_when(
      abs(cohens_d) >= 0.8 ~ "Grande (≥0.8)",
      abs(cohens_d) >= 0.5 ~ "Médio  (0.5–0.8)",
      abs(cohens_d) >= 0.2 ~ "Pequeno (0.2–0.5)",
      TRUE                 ~ "Negligível (<0.2)"
    )
  ) %>%
  arrange(FDR_BH)

cat("\nResultados por gene:\n")
print(resultados_genes %>%
        select(Gene, delta_z, t_statistic, p_ttest, FDR_BH,
               cohens_d, hedges_g, AUC, magnitude, sig),
      digits = 4)

# ----------------------------------------------------------------------
# 4.2 Score agregado (Σ z-score por amostra)
# ----------------------------------------------------------------------
score_por_amostra <- dados_conjuntos %>%
  filter(Gene %in% genes_destaque) %>%
  group_by(Amostra, Dataset, Grupo_Unificado, Grupo) %>%
  summarise(score = sum(Zscore, na.rm = TRUE), n_genes = n(), .groups = "drop")

doenca_score <- score_por_amostra$score[score_por_amostra$Grupo_Unificado == "Doença Renal"]
msc_score    <- score_por_amostra$score[score_por_amostra$Grupo_Unificado == "MSC"]

tt_sc  <- t.test(doenca_score, msc_score, var.equal = FALSE)
cd_sc  <- cohen.d(doenca_score, msc_score, conf.level = 0.95)
roc_sc <- roc(c(rep(1, length(doenca_score)), rep(0, length(msc_score))),
              c(doenca_score, msc_score), quiet = TRUE)
auc_ci_sc <- ci.auc(roc_sc, conf.level = 0.95)

cat("\n--- Score Agregado (Σ Z-score) —\n")
cat(sprintf("n (Doença): %d | n (MSC): %d\n", length(doenca_score), length(msc_score)))
cat(sprintf("Média Doença: %.3f ± %.3f | Média MSC: %.3f ± %.3f\n",
    mean(doenca_score), sd(doenca_score), mean(msc_score), sd(msc_score)))
cat(sprintf("Delta-Z: %.3f | t = %.3f | p = %s\n",
    mean(doenca_score) - mean(msc_score),
    tt_sc$statistic, format(tt_sc$p.value, digits = 3)))
cat(sprintf("IC 95%% da diferença: [%.3f, %.3f]\n", tt_sc$conf.int[1], tt_sc$conf.int[2]))
cat(sprintf("Cohen's d = %.3f [%.3f, %.3f] | Hedges' g = %.3f\n",
    cd_sc$estimate, cd_sc$conf.int[1], cd_sc$conf.int[2],
    cohen.d(doenca_score, msc_score, hedges.correction = TRUE)$estimate))
cat(sprintf("AUC = %.3f [%.3f, %.3f]\n",
    as.numeric(auc(roc_sc)), as.numeric(auc_ci_sc[1]), as.numeric(auc_ci_sc[3])))

# ----------------------------------------------------------------------
# 4.3 Forest plot Cohen's d
# ----------------------------------------------------------------------
p_forest <- ggplot(resultados_genes, aes(x = cohens_d, y = reorder(Gene, cohens_d))) +
  geom_vline(xintercept = 0,         linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = c(-0.8, 0.8), linetype = "dotted", color = "#e41a1c", alpha = 0.7) +
  geom_errorbarh(aes(xmin = cohens_d_CI_low, xmax = cohens_d_CI_high),
                 height = 0.3, color = "gray40", linewidth = 0.7) +
  geom_point(aes(color = magnitude, size = AUC)) +
  scale_color_manual(values = c(
    "Grande (≥0.8)"     = "#b71c1c",
    "Médio  (0.5–0.8)"  = "#e65100",
    "Pequeno (0.2–0.5)" = "#1565c0",
    "Negligível (<0.2)" = "gray60"
  )) +
  scale_size_continuous(range = c(2, 6), name = "AUC") +
  labs(title    = "Forest Plot — Cohen's d por Gene da Assinatura",
       subtitle = "Doença Renal vs MSC | Barras = IC 95% | Tamanho do ponto = AUC",
       x = "Cohen's d", y = NULL, color = "Magnitude",
       caption = "Linhas vermelhas = |d| = 0.8 (limiar 'grande')") +
  theme_bw(base_size = 12) +
  theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
        legend.position = "right")
ggsave("Forest_Plot_CohensD.png", p_forest, width = 10, height = 6, dpi = 300)

# Boxplot do score agregado por dataset
p_score_box <- ggplot(score_por_amostra, aes(x = Grupo_Unificado, y = score,
                                               fill = Grupo_Unificado)) +
  geom_boxplot(alpha = 0.75, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 2.5, alpha = 0.7) +
  stat_compare_means(comparisons = list(c("Doença Renal", "MSC")),
                     method = "wilcox.test", label = "p.format", size = 4) +
  scale_fill_manual(values = c("Doença Renal" = "#e41a1c", "MSC" = "#377eb8")) +
  facet_wrap(~Dataset, nrow = 1) +
  labs(title    = "Score Agregado da Assinatura (Σ Z-score)",
       subtitle = "Doença Renal vs MSC por dataset",
       x = NULL, y = "Σ Z-score", fill = "Grupo") +
  theme_classic(base_size = 12) +
  theme(plot.title    = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
        strip.background = element_rect(fill = "#37474F"),
        strip.text = element_text(color = "white", face = "bold"),
        legend.position = "top")
ggsave("Score_Assinatura_por_Dataset.png", p_score_box, width = 14, height = 7, dpi = 300)

# Curva ROC do score agregado
pdf("ROC_Score_Agregado.pdf", width = 6, height = 6)
plot(roc_sc,
     main = sprintf("ROC — Score Agregado\nAUC = %.3f [%.3f–%.3f]",
       as.numeric(auc(roc_sc)), as.numeric(auc_ci_sc[1]), as.numeric(auc_ci_sc[3])),
     col = "#b71c1c", lwd = 2.5, print.auc = TRUE)
abline(a = 0, b = 1, lty = 2, col = "gray60")
dev.off()

cat("✅ Parte 4 concluída — estatísticas calculadas e gráficos salvos.\n")


# ======================================================================
# PARTE 5 — MACHINE LEARNING: LASSO + ELASTICNET + RANDOM FOREST
# ======================================================================
# Objetivo central: demonstrar empiricamente que uma assinatura conjunta
# (Aguda + Crônica num único modelo) NÃO consegue classificar bem,
# justificando o uso de assinaturas individuais por doença.
#
# Por que LASSO?
#  • Penalização L1 → força coeficientes a zero: seleciona automaticamente
#    os genes mais informativos da assinatura.
#  • Resultado interpretável: genes com coeficiente ≠ 0 = candidatos
#    à assinatura mínima.
#  • Padrão em bioinformática (Tibshirani 1996; aplicado em centenas de
#    estudos de expressão renal publicados em Kidney Int., JASN, etc.).
#
# Por que também Random Forest?
#  • Captura interações não-lineares entre genes.
#  • Se RF também falha, a evidência contra assinatura conjunta é robusta
#    independentemente de pressuposto de linearidade.
# ======================================================================

cat("\n======================================================================\n")
cat("  PARTE 5 — MACHINE LEARNING: Assinatura Conjunta vs Individuais\n")
cat("======================================================================\n")

# ----------------------------------------------------------------------
# 5.1 Monta matriz features: amostras × genes (z-score)
#     Target: Aguda (IRA) vs Crônica (DRC + ND) — exclui MSC
# ----------------------------------------------------------------------
score_por_amostra <- score_por_amostra %>%
  mutate(tipo_doenca = case_when(
    Grupo %in% c("AKI", "uIRI")        ~ "Aguda",
    Grupo %in% c("DRC", "CKD", "ND", "DN") ~ "Crônica",
    TRUE                                ~ NA_character_
  ))

X_wide <- dados_conjuntos %>%
  filter(Gene %in% genes_destaque,
         !Grupo_Unificado == "MSC") %>%   # remove MSC → teste Aguda vs Crônica
  select(Amostra, Gene, Zscore, Grupo) %>%
  pivot_wider(names_from = Gene, values_from = Zscore, values_fn = mean) %>%
  mutate(tipo_doenca = case_when(
    Grupo %in% c("AKI", "uIRI")           ~ "Aguda",
    Grupo %in% c("DRC", "CKD", "ND", "DN") ~ "Crônica",
    TRUE                                   ~ NA_character_
  )) %>%
  filter(!is.na(tipo_doenca))

# Fallback: se não houver amostras sem MSC, compara Doença Renal vs MSC
if (nrow(X_wide) < 6 | n_distinct(X_wide$tipo_doenca) < 2) {
  cat("⚠️  Insuficiente para Aguda vs Crônica. Usando Doença Renal vs MSC.\n")
  X_wide <- dados_conjuntos %>%
    filter(Gene %in% genes_destaque) %>%
    select(Amostra, Gene, Zscore, Grupo_Unificado) %>%
    pivot_wider(names_from = Gene, values_from = Zscore, values_fn = mean) %>%
    rename(tipo_doenca = Grupo_Unificado)
}

gene_cols <- intersect(genes_destaque, colnames(X_wide))
X_mat <- as.matrix(X_wide[, gene_cols])
y_fac <- factor(X_wide$tipo_doenca)

n_folds <- ifelse(nrow(X_mat) < 20, nrow(X_mat), 10)   # LOO para n pequeno
cat(sprintf("Amostras: %d | Classes: %s | Genes: %d | CV: %d-fold\n",
    nrow(X_mat), paste(levels(y_fac), collapse = " vs "),
    ncol(X_mat), n_folds))

# ----------------------------------------------------------------------
# 5.2 LASSO (α = 1)
# ----------------------------------------------------------------------
set.seed(2026)
cv_lasso <- tryCatch(
  cv.glmnet(X_mat, y_fac, family = "binomial", alpha = 1,
            nfolds = n_folds, type.measure = "auc"),
  error = function(e) cv.glmnet(X_mat, y_fac, family = "binomial", alpha = 1,
                                 nfolds = n_folds, type.measure = "class")
)

auc_lasso   <- round(max(cv_lasso$cvm), 4)
lambda_min  <- cv_lasso$lambda.min
lambda_1se  <- cv_lasso$lambda.1se
coef_lasso  <- coef(cv_lasso, s = "lambda.1se")
genes_lasso <- rownames(coef_lasso)[coef_lasso[, 1] != 0]
genes_lasso <- genes_lasso[genes_lasso != "(Intercept)"]

coef_df <- if (length(genes_lasso) > 0) {
  data.frame(Gene = genes_lasso,
             Coeficiente = as.numeric(coef_lasso[genes_lasso, 1])) %>%
    arrange(desc(abs(Coeficiente)))
} else data.frame(Gene = character(), Coeficiente = numeric())

cat(sprintf("\nLASSO | AUC CV = %.4f | lambda.min = %.5f | lambda.1se = %.5f\n",
    auc_lasso, lambda_min, lambda_1se))
cat(sprintf("Genes selecionados (lambda.1se): %d\n", length(genes_lasso)))
if (nrow(coef_df) > 0) print(coef_df, digits = 4)

pdf("LASSO_CV_Curve.pdf", width = 8, height = 5)
plot(cv_lasso,
     main = sprintf("LASSO %d-fold CV | AUC = %.4f\nMeta: AUC baixa = assinatura conjunta inadequada",
                    n_folds, auc_lasso))
dev.off()

# ----------------------------------------------------------------------
# 5.3 ElasticNet (α = 0.5) — comparação
# ----------------------------------------------------------------------
set.seed(2026)
cv_enet <- tryCatch(
  cv.glmnet(X_mat, y_fac, family = "binomial", alpha = 0.5,
            nfolds = n_folds, type.measure = "auc"),
  error = function(e) NULL
)
auc_enet <- if (!is.null(cv_enet)) round(max(cv_enet$cvm), 4) else NA

# ----------------------------------------------------------------------
# 5.4 Random Forest
# ----------------------------------------------------------------------
oob_acc <- NA
imp_df  <- NULL
if (min(table(y_fac)) >= 2) {
  set.seed(2026)
  rf <- randomForest(x = X_mat, y = y_fac, ntree = 500,
                     mtry = max(1, floor(sqrt(ncol(X_mat)))),
                     importance = TRUE)
  oob_acc <- round(1 - rf$err.rate[500, "OOB"], 4)
  imp_df  <- data.frame(
    Gene = rownames(importance(rf)),
    Importancia_MDA = importance(rf)[, "MeanDecreaseAccuracy"]
  ) %>% arrange(desc(Importancia_MDA))
  cat(sprintf("\nRandom Forest | OOB Accuracy = %.4f\n", oob_acc))
  cat("Top 10 genes mais importantes (RF):\n")
  print(head(imp_df, 10), digits = 3)
} else {
  cat("⚠️  RF: amostras insuficientes (< 2 por classe).\n")
}

# ----------------------------------------------------------------------
# 5.5 Tabela comparativa — argumento para o manuscrito
# ----------------------------------------------------------------------
tabela_ml <- data.frame(
  Modelo = c("LASSO (α=1)", "ElasticNet (α=0.5)", "Random Forest"),
  Metrica = c("AUC 10-fold CV", "AUC 10-fold CV", "Accuracy OOB"),
  Valor = c(auc_lasso, auc_enet, oob_acc),
  Genes_Selecionados = c(length(genes_lasso), NA, NA),
  Interpretacao = c(
    ifelse(!is.na(auc_lasso) && auc_lasso < 0.70,
           "❌ Separação inadequada → assinatura conjunta inviável",
           "⚠️ Separação moderada — verificar"),
    ifelse(!is.na(auc_enet) && auc_enet < 0.70,
           "❌ Separação inadequada", "⚠️ Separação moderada"),
    ifelse(!is.na(oob_acc)  && oob_acc  < 0.70,
           "❌ Separação inadequada", "⚠️ Separação moderada")
  ),
  stringsAsFactors = FALSE
)

cat("\n--- Comparação de Modelos ---\n")
print(tabela_ml)

cat(sprintf("\nConclusão ML: AUC LASSO = %.4f | AUC ElasticNet = %.4f | RF Accuracy = %.4f\n",
    auc_lasso,
    ifelse(is.na(auc_enet), 0, auc_enet),
    ifelse(is.na(oob_acc),  0, oob_acc)))

if (!is.na(auc_lasso) && auc_lasso < 0.70) {
  cat("✅ AUC < 0.70 confirma empiricamente que uma assinatura CONJUNTA\n")
  cat("   (Aguda + Crônica) é inadequada — justifica assinaturas individuais.\n")
} else {
  cat("⚠️  Revise os grupos — esperado AUC baixo para a hipótese de separação.\n")
}

cat("✅ Parte 5 concluída.\n")


# ======================================================================
# PARTE 6 — EXPORTAÇÃO UNIFICADA
# ======================================================================

cat("\n======================================================================\n")
cat("  PARTE 6 — EXPORTAÇÃO\n")
cat("======================================================================\n")

# Tabela final para manuscrito
tabela_manuscrito <- resultados_genes %>%
  select(Gene, n_doenca, n_msc, delta_z,
         t_statistic, df, p_ttest, FDR_BH, FDR_Bonf,
         cohens_d, cohens_d_CI_low, cohens_d_CI_high,
         hedges_g, W_statistic, p_wilcox, FDR_wilcox_BH,
         AUC, AUC_CI95_low, AUC_CI95_high, magnitude, sig) %>%
  mutate(across(where(is.numeric), ~round(.x, 5)))

# Score agregado por amostra
score_export <- score_por_amostra %>%
  select(Amostra, Dataset, Grupo, tipo_doenca, score, n_genes) %>%
  mutate(across(where(is.numeric), ~round(.x, 5)))

lista_excel_final <- list(
  "Resumo_Intersecao"       = resumo,
  "Todos_Genes_Intersecao"  = final_table,
  "Estatisticas_por_Gene"   = tabela_manuscrito,
  "Score_Agregado_Amostras" = score_export,
  "Comparacao_ML"           = tabela_ml
)
if (!is.null(imp_df))  lista_excel_final[["RF_Importancia"]]      <- imp_df
if (nrow(coef_df) > 0) lista_excel_final[["LASSO_Coeficientes"]] <- coef_df

write.xlsx(lista_excel_final, "Pipeline_Completo_Resultados.xlsx", overwrite = TRUE)

cat("\n======================================================================\n")
cat("  PIPELINE CONCLUÍDO\n")
cat("======================================================================\n")
cat("Arquivos gerados:\n")
cat("  Pipeline_Completo_Resultados.xlsx\n")
cat("    ↳ abas: Resumo_Intersecao | Todos_Genes_Intersecao\n")
cat("            Estatisticas_por_Gene | Score_Agregado_Amostras\n")
cat("            Comparacao_ML | RF_Importancia | LASSO_Coeficientes\n\n")
cat("  VennDiagram_4_DEGs.png\n")
cat("  Scatter_Genes_Multiplos_FC4.png\n")
cat("  Plot_Linhas_Genes_Destaque.png\n")
cat("  Plot_Linhas_Facetado.png\n")
cat("  Heatmap_Log2FC_Genes_Destaque.png\n")
cat("  Zscore_Doenca_Renal_vs_MSC.png\n")
cat("  Score_Assinatura_por_Dataset.png\n")
cat("  Forest_Plot_CohensD.png\n")
cat("  ROC_Score_Agregado.pdf\n")
cat("  LASSO_CV_Curve.pdf\n")
cat("======================================================================\n")
