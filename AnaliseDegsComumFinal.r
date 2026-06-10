# ======================================================
# ANÁLISE DE INTERSEÇÃO ENTRE 4 DATASETS DE DEGs
# ======================================================

# 1. CARREGAR BIBLIOTECAS NECESSÁRIAS
library(dplyr)
library(tidyr)
library(openxlsx)
library(ggVennDiagram)
library(ggplot2)

# 2. CARREGAR OS 4 DATASETS (AJUSTE OS CAMINHOS)
GSE1 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE1/GSE1DEG_LFC1.25.csv")
GSE2 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE3/GSE3DEG_LFC1.25.csv")
GSE3 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE5/GSE4DEG_LFC1.25.csv")
GSE4 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE6/GSE6DEG_LFC1.25.csv")

# Adicionar identificador de dataset
GSE1$Dataset <- "GSE1"
GSE2$Dataset <- "GSE2"
GSE3$Dataset <- "GSE3"
GSE4$Dataset <- "GSE4"

# Juntar todos os dados
all_data <- bind_rows(GSE1, GSE2, GSE3, GSE4)

# 3. LISTAS DE GENES ÚNICOS POR DATASET
genes_list <- list(
  GSE1 = unique(GSE1$SYMBOL),
  GSE2 = unique(GSE2$SYMBOL),
  GSE3 = unique(GSE3$SYMBOL),
  GSE4 = unique(GSE4$SYMBOL)
)

# 4. FUNÇÃO PARA MARCAR PRESENÇA NOS DATASETS
marcar_presenca <- function(gene) {
  presentes <- names(genes_list)[sapply(genes_list, function(x) gene %in% x)]
  return(paste(presentes, collapse = "+"))
}

# 5. IDENTIFICAR TODAS AS INTERSEÇÕES
# Genes únicos por dataset
unicos <- list()
for (nome in names(genes_list)) {
  outros <- setdiff(names(genes_list), nome)
  unicos[[nome]] <- setdiff(genes_list[[nome]], unlist(genes_list[outros]))
}

# Interseções de 2 datasets
intersecoes2 <- list()
pares <- combn(names(genes_list), 2, simplify = FALSE)
for (par in pares) {
  nome <- paste(par, collapse = "_")
  outros <- setdiff(names(genes_list), par)
  intersecoes2[[nome]] <- intersect(genes_list[[par[1]]], genes_list[[par[2]]]) %>%
    setdiff(unlist(genes_list[outros]))
}

# Interseções de 3 datasets
intersecoes3 <- list()
trios <- combn(names(genes_list), 3, simplify = FALSE)
for (trio in trios) {
  nome <- paste(trio, collapse = "_")
  restante <- setdiff(names(genes_list), trio)
  intersecoes3[[nome]] <- Reduce(intersect, genes_list[trio]) %>%
    setdiff(unlist(genes_list[restante]))
}

# Interseção de todos os 4 datasets
todos_4 <- Reduce(intersect, genes_list)

# 6. CRIAR TABELA MASTER
master_table <- data.frame()

# Adicionar genes únicos
for (nome in names(unicos)) {
  if (length(unicos[[nome]]) > 0) {
    df <- data.frame(
      SYMBOL = unicos[[nome]],
      Overlap_Group = paste0(nome, "_unique"),
      Present_In = nome
    )
    master_table <- bind_rows(master_table, df)
  }
}

# Adicionar interseções de 2
for (nome in names(intersecoes2)) {
  if (length(intersecoes2[[nome]]) > 0) {
    df <- data.frame(
      SYMBOL = intersecoes2[[nome]],
      Overlap_Group = nome,
      Present_In = gsub("_", "+", nome)
    )
    master_table <- bind_rows(master_table, df)
  }
}

# Adicionar interseções de 3
for (nome in names(intersecoes3)) {
  if (length(intersecoes3[[nome]]) > 0) {
    df <- data.frame(
      SYMBOL = intersecoes3[[nome]],
      Overlap_Group = paste0(nome, "_only"),
      Present_In = gsub("_", "+", nome)
    )
    master_table <- bind_rows(master_table, df)
  }
}

# Adicionar todos os 4
if (length(todos_4) > 0) {
  df <- data.frame(
    SYMBOL = todos_4,
    Overlap_Group = "All_Four",
    Present_In = "GSE1+GSE2+GSE3+GSE4"
  )
  master_table <- bind_rows(master_table, df)
}

# 7. ADICIONAR DADOS DE EXPRESSÃO (log2FC, pvalor, padj)
final_table <- master_table %>%
  left_join(
    all_data %>%
      dplyr::select(SYMBOL, Dataset, log2FoldChange, pvalue, padj) %>%
      pivot_wider(
        names_from = Dataset,
        values_from = c(log2FoldChange, pvalue, padj),
        names_sep = "_"
      ),
    by = "SYMBOL"
  ) %>%
  arrange(Overlap_Group, SYMBOL)

# 8. RESUMO ESTATÍSTICO (VERSÃO CORRIGIDA)
resumo <- final_table %>%
  group_by(Overlap_Group) %>%
  summarise(
    Genes = n(),
    .groups = "drop"
  ) %>%
  mutate(
    Descricao = case_when(
      Overlap_Group == "All_Four" ~ "Presente em todos os 4 datasets",
      grepl("_unique", Overlap_Group) ~ paste0("Apenas no ", gsub("_unique", "", Overlap_Group)),
      grepl("_only", Overlap_Group) ~ {
        grupos <- gsub("_only", "", Overlap_Group)
        paste0("Apenas nos ", gsub("_", " e ", grupos))
      },
      TRUE ~ paste0("Presente em ", gsub("_", " e ", Overlap_Group))
    )
  )
# 9. EXPORTAR PARA EXCEL
lista_excel <- list(
  "Resumo" = resumo,
  "Todos_Genes" = final_table
)

# Adicionar abas separadas por grupo de sobreposição
for (grupo in unique(final_table$Overlap_Group)) {
  lista_excel[[grupo]] <- final_table %>% dplyr::filter(Overlap_Group == grupo)
}

write.xlsx(lista_excel, "Intersecao_4_DEGs.xlsx", overwrite = TRUE)

# 10. DIAGRAMA DE VENN PARA 4 CONJUNTOS
venn_plot <- ggVennDiagram(
  genes_list,
  label_alpha = 0,
  edge_size = 0.8,
  set_size = 4
) +
  scale_fill_gradient(low = "white", high = "red") +
  labs(title = "Sobreposição de DEGs entre 4 Datasets") +
  theme(legend.position = "none")

print(venn_plot)
ggsave("VennDiagram_4_DEGs.png", venn_plot, width = 8, height = 7, dpi = 300)

# 11. RELATÓRIO FINAL NO CONSOLE
cat("\n========================================\n")
cat("       RESUMO DA ANÁLISE\n")
cat("========================================\n")
print(resumo)
cat("\n✅ Arquivo Excel salvo: Intersecao_4_DEGs.xlsx\n")
cat("✅ Diagrama de Venn salvo: VennDiagram_4_DEGs.png\n")

# ======================================================
# GRÁFICO - SOMENTE GENES EM ≥2 DATASETS
# DESTAQUE APENAS PARA |Log2FC| > 4
# ======================================================

library(ggrepel)

# 1. CALCULAR MÉDIAS POR GENE
calcular_medias_por_gene <- function(all_data) {
  
  medias_genes <- all_data %>%
    group_by(SYMBOL) %>%
    summarise(
      n_datasets = n_distinct(Dataset),
      media_abs_log2fc = mean(abs(log2FoldChange), na.rm = TRUE),
      media_padj = mean(padj, na.rm = TRUE),
      neg_log10_padj = -log10(max(media_padj, 1e-100, na.rm = TRUE)),
      .groups = 'drop'
    ) %>%
    dplyr::filter(!is.na(media_abs_log2fc), 
           !is.na(media_padj),
           is.finite(neg_log10_padj)) %>%
    mutate(
      Categoria = case_when(
        n_datasets == 2 ~ "2 datasets",
        n_datasets == 3 ~ "3 datasets",
        n_datasets == 4 ~ "4 datasets"
      ),
      Categoria = factor(Categoria, levels = c("2 datasets", "3 datasets", "4 datasets")),
      
      # Marcar genes com média |Log2FC| > 4
      destaque = media_abs_log2fc > 4
    ) %>%
    # Filtrar apenas genes em 2, 3 ou 4 datasets
    dplyr::filter(n_datasets >= 2)
  
  return(medias_genes)
}

# 2. CALCULAR AS MÉDIAS (APENAS GENES EM ≥2 DATASETS)
medias_genes <- calcular_medias_por_gene(all_data)

# 3. FILTRAR GENES COM |Log2FC| > 4
genes_destaque <- medias_genes %>% dplyr::filter(destaque == TRUE)

cat("\n========================================\n")
cat("   GENES EM MÚLTIPLOS DATASETS (≥2)\n")
cat("========================================\n")
cat(sprintf("Total de genes em ≥2 datasets: %d\n", nrow(medias_genes)))
cat(sprintf("  - Em 2 datasets: %d\n", sum(medias_genes$n_datasets == 2)))
cat(sprintf("  - Em 3 datasets: %d\n", sum(medias_genes$n_datasets == 3)))
cat(sprintf("  - Em 4 datasets: %d\n", sum(medias_genes$n_datasets == 4)))

cat("\n========================================\n")
cat("   GENES COM |Log2FC| MÉDIO > 4 (DESTAQUE)\n")
cat("========================================\n")
cat(sprintf("Total de genes com |Log2FC| > 4: %d\n", nrow(genes_destaque)))
cat("\nDistribuição por número de datasets:\n")
print(table(genes_destaque$n_datasets))

# Criar uma nova coluna que combine Categoria com status de destaque
medias_genes$Categoria_com_destaque <- ifelse(
  medias_genes$SYMBOL %in% genes_destaque$SYMBOL,
  as.character(medias_genes$Categoria),
  "Outros genes"
)

# Definir as cores
cores_custom <- c(
  "2 datasets" = "#1f78b4",   # Azul
  "3 datasets" = "#33a02c",   # Verde
  "4 datasets" = "#e31a23",   # Vermelho
  "Outros genes" = "gray70"    # Cinza
)

# Gráfico modificado
scatter_plot_fc4 <- ggplot(medias_genes, 
                           aes(x = media_abs_log2fc, 
                               y = neg_log10_padj)) +
  
  # Todos os pontos (agora com a nova categoria)
  geom_point(aes(color = Categoria_com_destaque),
             size = 2.5, alpha = 0.6) +
  
  # Nomes APENAS para genes com |Log2FC| > 4
  geom_text_repel(data = genes_destaque,
                  aes(label = SYMBOL, 
                      color = Categoria),
                  size = 4,
                  fontface = "bold",
                  box.padding = 0.4,
                  point.padding = 0.3,
                  segment.color = "gray40",
                  segment.size = 0.4,
                  max.overlaps = 30,
                  force = 4,
                  force_pull = 1) +
  
  # Linha vertical em |Log2FC| = 4
  geom_vline(xintercept = 4, linetype = "dashed", color = "darkorange", size = 0.8, alpha = 0.8) +
  
  # Linhas de referência
  geom_vline(xintercept = 1, linetype = "dotted", color = "gray50", size = 0.5, alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "gray50", size = 0.5, alpha = 0.5) +
  
  # Anotação
  annotate("text", 
           x = 4.2, 
           y = y_max * 0.95,
           label = "|Log2FC| = 4",
           color = "darkorange",
           size = 4,
           fontface = "bold",
           hjust = 0) +
  
  # Escala de cores modificada
  scale_color_manual(
    values = cores_custom,
    name = "Número de Datasets",
    breaks = c("2 datasets", "3 datasets", "4 datasets"),  # Mostra apenas estas na legenda
    drop = FALSE
  ) +
  
  # Escalas (mantém igual)
  scale_y_continuous(
    limits = c(0, y_max * 1.05),
    expand = c(0.02, 0.02),
    breaks = pretty(c(0, y_max), n = 10)
  ) +
  
  scale_x_continuous(
    limits = c(0, x_max * 1.05),
    expand = c(0.02, 0.02),
    breaks = pretty(c(0, x_max), n = 8)
  ) +
  
  # Labels
  labs(
    title = "Genes Diferencialmente Expressos - Análise Integrada",
    subtitle = paste0("Apenas genes presentes em ≥2 datasets | Destaque para |Log2FC| > 4 (", 
                      nrow(genes_destaque), " genes nomeados) | Pontos cinza = genes sem nome"),
    x = "Média do |Log2 Fold Change|",
    y = "-log10(Média do p-valor ajustado)",
    caption = paste0("Linha tracejada laranja = limiar para destaque (|Log2FC| = 4)\n",
                     "Cores: Azul (2 datasets) | Verde (3 datasets) | Vermelho (4 datasets)\n",
                     "Linhas pontilhadas: |Log2FC| = 1 e padj = 0.05")
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
    plot.caption = element_text(hjust = 0.5, size = 9, color = "gray40", lineheight = 1.2),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    panel.grid.major = element_line(color = "gray95", size = 0.3),
    panel.grid.minor = element_blank()
  )

# Exibir gráfico
print(scatter_plot_fc4)

# 6. VERSÃO COM PONTOS MAIORES PARA GENES FC>4
scatter_plot_fc4_destacado <- ggplot(medias_genes, 
                                     aes(x = media_abs_log2fc, 
                                         y = neg_log10_padj)) +
  
  # Pontos para genes sem destaque (|Log2FC| <= 4)
  geom_point(data = filter(medias_genes, destaque == FALSE),
             aes(color = Categoria),
             size = 2, alpha = 0.5) +
  
  # Pontos MAIORES para genes com |Log2FC| > 4
  geom_point(data = genes_destaque,
             aes(color = Categoria),
             size = 5.5, alpha = 0.9, stroke = 0.8) +
  
  # Nomes APENAS para genes com |Log2FC| > 4
  geom_text_repel(data = genes_destaque,
                  aes(label = SYMBOL, 
                      color = Categoria),
                  size = 4.5,
                  fontface = "bold",
                  box.padding = 0.5,
                  point.padding = 0.4,
                  segment.color = "gray30",
                  segment.size = 0.5,
                  max.overlaps = 30,
                  force = 5) +
  
  # Linha vertical em |Log2FC| = 4
  geom_vline(xintercept = 4, linetype = "solid", color = "darkorange", size = 1, alpha = 0.9) +
  
  # Linhas de referência
  geom_vline(xintercept = 1, linetype = "dotted", color = "gray50", size = 0.5, alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dotted", color = "gray50", size = 0.5, alpha = 0.5) +
  
  # Anotação
  annotate("text", 
           x = 4.2, 
           y = y_max * 0.95,
           label = "|Log2FC| = 4 (limiar para destaque)",
           color = "darkorange",
           size = 4,
           fontface = "bold",
           hjust = 0) +
  
  # Escala de cores
  scale_color_manual(
    values = c(
      "2 datasets" = "#1f78b4",
      "3 datasets" = "#33a02c",
      "4 datasets" = "#e31a23"
    ),
    name = "Número de Datasets"
  ) +
  
  # Escalas
  scale_y_continuous(limits = c(0, y_max * 1.05), expand = c(0.02, 0.02)) +
  scale_x_continuous(limits = c(0, x_max * 1.05), expand = c(0.02, 0.02)) +
  
  # Labels
  labs(
    title = "Genes Diferencialmente Expressos - Destaque para |Log2FC| > 4",
    subtitle = paste0("Apenas genes em ≥2 datasets | Pontos maiores e nomes em negrito para |Log2FC| > 4 (", 
                      nrow(genes_destaque), " genes)"),
    x = "Média do |Log2 Fold Change|",
    y = "-log10(Média do p-valor ajustado)",
    caption = "Cores: Azul (2 datasets) | Verde (3 datasets) | Vermelho (4 datasets)"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
    plot.caption = element_text(hjust = 0.5, size = 10, color = "gray40"),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    panel.grid.major = element_line(color = "gray95", size = 0.3)
  )

print(scatter_plot_fc4_destacado)

# 7. SALVAR GRÁFICOS
ggsave("Scatter_Genes_Multiplos_FC4_Nomeados.png", 
       scatter_plot_fc4, 
       width = 14, height = 10, dpi = 300)

ggsave("Scatter_Genes_Multiplos_FC4_Destacado.png", 
       scatter_plot_fc4_destacado, 
       width = 14, height = 10, dpi = 300)

# 8. EXPORTAR LISTAS
# Lista completa de genes em ≥2 datasets
genes_multiplos_export <- medias_genes %>%
  arrange(desc(n_datasets), desc(media_abs_log2fc)) %>%
  select(SYMBOL, n_datasets, Categoria, media_abs_log2fc, neg_log10_padj, media_padj)

write.csv(genes_multiplos_export, "Lista_Genes_Multiplos_Datasets.csv", row.names = FALSE)

# Lista apenas dos genes com FC>4
genes_destaque_export <- genes_destaque %>%
  arrange(desc(n_datasets), desc(media_abs_log2fc)) %>%
  select(SYMBOL, n_datasets, Categoria, media_abs_log2fc, neg_log10_padj, media_padj)

write.csv(genes_destaque_export, "Genes_Log2FC_maior_4.csv", row.names = FALSE)

# 9. RELATÓRIO FINAL
cat("\n========================================\n")
cat("   GENES COM |Log2FC| MÉDIO > 4 (DESTAQUE)\n")
cat("========================================\n")

cat("\n🔴 GENES EM 4 DATASETS COM FC>4:\n")
genes_4 <- genes_destaque %>% filter(n_datasets == 4) %>% pull(SYMBOL)
if(length(genes_4) > 0) {
  cat(paste(genes_4, collapse = ", "))
} else {
  cat("Nenhum")
}

cat("\n\n🟢 GENES EM 3 DATASETS COM FC>4:\n")
genes_3 <- genes_destaque %>% filter(n_datasets == 3) %>% pull(SYMBOL)
if(length(genes_3) > 0) {
  cat(paste(genes_3, collapse = ", "))
} else {
  cat("Nenhum")
}

cat("\n\n🔵 GENES EM 2 DATASETS COM FC>4:\n")
genes_2 <- genes_destaque %>% filter(n_datasets == 2) %>% pull(SYMBOL)
if(length(genes_2) > 0) {
  cat(paste(genes_2, collapse = ", "))
} else {
  cat("Nenhum")
}

cat("\n\n========================================\n")
cat("✅ Arquivos gerados:\n")
cat("   - Scatter_Genes_Multiplos_FC4_Nomeados.png\n")
cat("   - Scatter_Genes_Multiplos_FC4_Destacado.png\n")
cat("   - Lista_Genes_Multiplos_Datasets.csv (todos os genes em ≥2 datasets)\n")
cat("   - Genes_Log2FC_maior_4.csv (apenas genes com FC>4)\n")


# ======================================================
# GRÁFICO DE LINHAS - LOG2FC POR DATASET
# GENES EM DESTAQUE (|Log2FC| > 4 E ≥2 DATASETS)
# ======================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# 1. IDENTIFICAR OS GENES EM DESTAQUE (DO GRÁFICO ANTERIOR)
# Genes com |Log2FC| médio > 4 e presentes em ≥2 datasets
genes_destaque <- medias_genes %>% 
  dplyr::filter(destaque == TRUE) %>% 
  pull(SYMBOL)

cat("\n========================================\n")
cat("   GENES EM DESTAQUE PARA ANÁLISE\n")
cat("========================================\n")
cat(sprintf("Total de genes a serem plotados: %d\n", length(genes_destaque)))
cat("\nGenes:\n")
cat(paste(genes_destaque, collapse = ", "))

# 2. EXTRAIR OS DADOS DE EXPRESSÃO PARA ESSES GENES
# Combinar dados dos 4 datasets
dados_linhas <- bind_rows(
  GSE1 %>% dplyr::filter(SYMBOL %in% genes_destaque) %>% 
    dplyr::select(SYMBOL, log2FoldChange, padj) %>% 
    mutate(Dataset = "GSE1", Dataset_num = 1),
  
  GSE2 %>% dplyr::filter(SYMBOL %in% genes_destaque) %>% 
    dplyr::select(SYMBOL, log2FoldChange, padj) %>% 
    mutate(Dataset = "GSE2", Dataset_num = 2),
  
  GSE3 %>% dplyr::filter(SYMBOL %in% genes_destaque) %>% 
    dplyr::select(SYMBOL, log2FoldChange, padj) %>% 
    mutate(Dataset = "GSE3", Dataset_num = 3),
  
  GSE4 %>% dplyr::filter(SYMBOL %in% genes_destaque) %>% 
    dplyr::select(SYMBOL, log2FoldChange, padj) %>% 
    mutate(Dataset = "GSE4", Dataset_num = 4)
)

# Verificar se todos os genes foram encontrados
genes_encontrados <- unique(dados_linhas$SYMBOL)
genes_faltantes <- setdiff(genes_destaque, genes_encontrados)

if(length(genes_faltantes) > 0) {
  cat("\n\n⚠️ Genes não encontrados em nenhum dataset:\n")
  cat(paste(genes_faltantes, collapse = ", "))
}

# 3. GRAFICO DE LINHAS - VERSÃO 1 (TODOS OS GENES JUNTOS)
plot_linhas_1 <- ggplot(dados_linhas, aes(x = Dataset, y = log2FoldChange, 
                                          color = SYMBOL, group = SYMBOL)) +
  
  geom_line(size = 1.2, alpha = 0.8) +
  geom_point(size = 3.5, alpha = 0.9) +
  
  # Linha de referência em y = 0
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", size = 0.8) +
  
  # Linhas de referência em y = 1 e y = -1 (limiar comum)
  geom_hline(yintercept = 1, linetype = "dotted", color = "gray70", size = 0.5) +
  geom_hline(yintercept = -1, linetype = "dotted", color = "gray70", size = 0.5) +
  
  # Labels
  labs(
    title = "Perfil de Expressão Diferencial - Genes em Destaque",
    subtitle = paste0("Genes com |Log2FC| médio > 4 | Total: ", length(genes_destaque), " genes"),
    x = "Dataset",
    y = "Log2 Fold Change",
    color = "Gene",
    caption = "Linha pontilhada: |Log2FC| = 1 | Linha tracejada: Log2FC = 0"
  ) +
  
  # Paleta de cores (usando uma paleta diferenciada)
  scale_color_brewer(palette = "Set1") +
  
  # Tema
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
    plot.caption = element_text(hjust = 0.5, size = 9, color = "gray40"),
    axis.text.x = element_text(size = 11, face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 9)
  )

print(plot_linhas_1)

# 4. GRÁFICO DE LINHAS - VERSÃO 2 (FACETADO POR GENE)
plot_linhas_2 <- ggplot(dados_linhas, aes(x = Dataset, y = log2FoldChange, 
                                          group = 1)) +
  
  geom_line(color = "steelblue", size = 1.2, alpha = 0.8) +
  geom_point(color = "darkred", size = 3.5, alpha = 0.9) +
  
  # Linha de referência em y = 0
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", size = 0.8) +
  
  # Facetas por gene
  facet_wrap(~SYMBOL, scales = "free_y", ncol = 2) +
  
  # Labels
  labs(
    title = "Perfil de Expressão Diferencial por Gene",
    subtitle = paste0("Cada painel representa um gene | Genes com |Log2FC| médio > 4"),
    x = "Dataset",
    y = "Log2 Fold Change",
    caption = "Valores positivos = upregulados | Valores negativos = downregulados"
  ) +
  
  # Tema
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
    plot.caption = element_text(hjust = 0.5, size = 9, color = "gray40"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    strip.background = element_rect(fill = "lightgray", color = "white"),
    strip.text = element_text(face = "bold", size = 11)
  )

print(plot_linhas_2)

# 5. GRÁFICO DE BARRAS - VERSÃO ALTERNATIVA
plot_barras <- ggplot(dados_linhas, aes(x = Dataset, y = log2FoldChange, fill = SYMBOL)) +
  
  geom_bar(stat = "identity", position = position_dodge(0.9), alpha = 0.8) +
  
  # Linha de referência
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50", size = 0.8) +
  
  # Labels
  labs(
    title = "Expressão Diferencial por Dataset - Genes em Destaque",
    subtitle = paste0("Genes com |Log2FC| médio > 4"),
    x = "Dataset",
    y = "Log2 Fold Change",
    fill = "Gene"
  ) +
  
  scale_fill_brewer(palette = "Set1") +
  
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
    axis.text.x = element_text(size = 11, face = "bold"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

print(plot_barras)

# 6. HEATMAP - VISUALIZAÇÃO DA EXPRESSÃO
library(reshape2)

# Preparar matriz para heatmap
heatmap_data <- dados_linhas %>%
  select(SYMBOL, Dataset, log2FoldChange) %>%
  pivot_wider(names_from = Dataset, values_from = log2FoldChange) %>%
  column_to_rownames("SYMBOL")

# Preencher NAs com 0 (se algum gene não aparecer em algum dataset)
heatmap_data[is.na(heatmap_data)] <- 0

# Criar heatmap
library(pheatmap)

plot_heatmap <- pheatmap(
  heatmap_data,
  main = "Heatmap - Log2FC dos Genes em Destaque",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize = 12,
  fontsize_row = 11,
  fontsize_col = 12,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  border_color = "gray80",
  cellwidth = 50,
  cellheight = 30
)

# 7. TABELA RESUMO POR GENE
tabela_resumo <- dados_linhas %>%
  group_by(SYMBOL) %>%
  summarise(
    n_datasets = n_distinct(Dataset),
    datasets_presentes = paste(sort(unique(Dataset)), collapse = ", "),
    media_log2fc = mean(log2FoldChange, na.rm = TRUE),
    sd_log2fc = sd(log2FoldChange, na.rm = TRUE),
    min_log2fc = min(log2FoldChange, na.rm = TRUE),
    max_log2fc = max(log2FoldChange, na.rm = TRUE),
    direcao = ifelse(all(log2FoldChange > 0), "Sempre Up",
                     ifelse(all(log2FoldChange < 0), "Sempre Down", "Misto")),
    .groups = 'drop'
  ) %>%
  arrange(desc(media_log2fc))

cat("\n\n========================================\n")
cat("   TABELA RESUMO DOS GENES EM DESTAQUE\n")
cat("========================================\n")
print(tabela_resumo)

# 8. SALVAR GRÁFICOS
ggsave("Plot_Linhas_Genes_Destaque_Juntos.png", plot_linhas_1, width = 12, height = 8, dpi = 300)
ggsave("Plot_Linhas_Genes_Destaque_Facetado.png", plot_linhas_2, width = 14, height = 10, dpi = 300)
ggsave("Plot_Barras_Genes_Destaque.png", plot_barras, width = 12, height = 8, dpi = 300)

# Salvar heatmap (pheatmap não funciona com ggsave diretamente)
png("Heatmap_Genes_Destaque.png", width = 10, height = 8, units = "in", res = 300)
plot_heatmap
dev.off()

# 9. EXPORTAR TABELAS
write.csv(tabela_resumo, "Resumo_Genes_Destaque.csv", row.names = FALSE)
write.csv(dados_linhas, "Dados_Completos_Genes_Destaque.csv", row.names = FALSE)

# 10. RELATÓRIO FINAL
cat("\n========================================\n")
cat("   RESUMO FINAL\n")
cat("========================================\n")
cat("\n📊 Padrões de expressão:\n")
print(table(tabela_resumo$direcao))

cat("\n✅ Arquivos gerados:\n")
cat("   - Plot_Linhas_Genes_Destaque_Juntos.png (todos os genes no mesmo gráfico)\n")
cat("   - Plot_Linhas_Genes_Destaque_Facetado.png (um painel por gene)\n")
cat("   - Plot_Barras_Genes_Destaque.png (versão em barras)\n")
cat("   - Heatmap_Genes_Destaque.png (heatmap da expressão)\n")
cat("   - Resumo_Genes_Destaque.csv (estatísticas por gene)\n")
cat("   - Dados_Completos_Genes_Destaque.csv (dados brutos)\n")


# ======================================================
# ANÁLISE DE Z-SCORE - GENES EM DESTAQUE
# COMPARAÇÃO ENTRE DOENÇA RENAL vs MSC
# ======================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(tibble)

# 1. CARREGAR ARQUIVOS VST (AJUSTE OS CAMINHOS)
carregar_vst <- function(caminho, nome) {
  dados <- read.csv(caminho, stringsAsFactors = FALSE, check.names = FALSE)
  symbols <- dados[[2]]
  
  # Filtro seguro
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
  
  cat("✅", nome, "-", nrow(dados_numericos), "genes,", ncol(dados_numericos), "amostras\n")
  return(dados_numericos)
}

# Carregar os 4 datasets VST
cat("\n=== CARREGANDO ARQUIVOS VST ===\n")
vst_gse1 <- carregar_vst("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE1/GSE1Expressao_Transformada_VST.csv", "GSE1")
vst_gse2 <- carregar_vst("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE3/GSE3Expressao_Transformada_VST.csv", "GSE2")
vst_gse3 <- carregar_vst("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE5/GSE299500_Results/GSE299500_VST_Normalized_Expression.csv", "GSE3")
vst_gse4 <- carregar_vst("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE6/GSE262787_Expressao_Transformada_VST.csv", "GSE4")


# 2. FUNÇÃO PARA CALCULAR Z-SCORE POR GENE
zscore_por_gene <- function(expr_df) {
  expr_matrix <- as.matrix(expr_df)
  gene_means <- rowMeans(expr_matrix, na.rm = TRUE)
  gene_sd <- apply(expr_matrix, 1, sd, na.rm = TRUE)
  gene_sd[gene_sd == 0] <- 1  # Evitar divisão por zero
  z_matrix <- (expr_matrix - gene_means) / gene_sd
  z_df <- as.data.frame(z_matrix)
  return(z_df)
}

# 3. CALCULAR Z-SCORE PARA CADA DATASET
cat("\n=== CALCULANDO Z-SCORE ===\n")
z_gene_gse1 <- zscore_por_gene(vst_gse1)
z_gene_gse2 <- zscore_por_gene(vst_gse2)
z_gene_gse3 <- zscore_por_gene(vst_gse3)
z_gene_gse4 <- zscore_por_gene(vst_gse4)
cat("✅ Z-scores calculados para todos os datasets\n")

# 4. DEFINIR OS GENES EM DESTAQUE (DO GRÁFICO ANTERIOR)
genes_destaque <- medias_genes %>% 
  dplyr::filter(destaque == TRUE) %>% 
  pull(SYMBOL)

cat("\n========================================\n")
cat("   GENES EM DESTAQUE PARA ANÁLISE Z-SCORE\n")
cat("========================================\n")
cat(sprintf("Total de genes: %d\n", length(genes_destaque)))
cat("\nGenes:\n")
cat(paste(genes_destaque, collapse = ", "))

# 5. DEFINIR GRUPOS PARA CADA DATASET (baseado no seu script original)
# GSE1: 4 amostras -> AKI, AKI, MSC, MSC
grupos_gse1 <- c("AKI", "AKI", "MSC", "MSC")

# GSE2: 4 amostras -> CKD, CKD, CKD, MSC, MSC, MSC  
grupos_gse2 <- c("ND", "ND", "ND", "ND")

# GSE3: 4 amostras -> DN, DN, MSC, MSC
grupos_gse3 <- c("DRC", "DRC", "MSC", "MSC")

# GSE4: 4 amostras -> uIRI, uIRI, MSC, MSC (ajuste conforme seus dados)
grupos_gse4 <- c("AKI", "AKI", "AKI", "MSC", "MSC", "MSC")

# 6. FUNÇÃO PARA PREPARAR DADOS DE Z-SCORE DOS GENES DESTAQUE
preparar_dados_zscore <- function(z_df, grupos, dataset_nome, genes_alvo) {
  
  # Verificar quais genes estão presentes
  genes_presentes <- genes_alvo[genes_alvo %in% rownames(z_df)]
  
  if(length(genes_presentes) == 0) {
    cat("⚠️ Nenhum gene encontrado em", dataset_nome, "\n")
    return(NULL)
  }
  
  # Extrair dados dos genes
  dados <- z_df[genes_presentes, , drop = FALSE] %>%
    as.data.frame() %>%
    rownames_to_column("Gene") %>%
    pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
    mutate(
      Dataset = dataset_nome,
      Grupo = case_when(
        grupos[as.numeric(factor(Amostra, levels = colnames(z_df)))] == "MSC" ~ "MSC",
        TRUE ~ "Doença Renal"
      )
    )
  
  return(dados)
}

# 7. PREPARAR DADOS COMBINADOS
cat("\n=== PREPARANDO DADOS DE Z-SCORE ===\n")

dados_zscore <- bind_rows(
  preparar_dados_zscore(z_gene_gse1, grupos_gse1, "GSE1", genes_destaque),
  preparar_dados_zscore(z_gene_gse2, grupos_gse2, "GSE2", genes_destaque),
  preparar_dados_zscore(z_gene_gse3, grupos_gse3, "GSE3", genes_destaque),
  preparar_dados_zscore(z_gene_gse4, grupos_gse4, "GSE4", genes_destaque)
)

# Verificar dados
cat(sprintf("Total de observações: %d\n", nrow(dados_zscore)))
cat(sprintf("Genes encontrados: %d\n", n_distinct(dados_zscore$Gene)))
cat("Grupos:", paste(unique(dados_zscore$Grupo), collapse = ", "), "\n")

# 8. GRÁFICO 1: BOXPLOT COMPARATIVO (Doença Renal vs MSC)
plot_boxplot <- ggplot(dados_zscore, aes(x = Gene, y = Zscore, fill = Grupo)) +
  
  geom_boxplot(alpha = 0.7, outlier.shape = NA, position = position_dodge(0.8)) +
  
  # Adicionar pontos individuais
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
              size = 1.5, alpha = 0.5) +
  
  # Linha de referência em Z = 0
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 0.8) +
  
  # Cores
  scale_fill_manual(
    values = c("Doença Renal" = "#e41a1c", "MSC" = "#377eb8"),
    name = "Grupo"
  ) +
  
  # Labels
  labs(
    title = "Comparação de Z-score entre Doença Renal e MSC",
    subtitle = paste0("Genes com |Log2FC| médio > 4 | Total: ", length(genes_destaque), " genes"),
    x = "Gene",
    y = "Z-score",
    caption = "Z-score = (expressão - média_gene) / sd_gene | Valores positivos = expressão acima da média"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
    plot.caption = element_text(hjust = 0.5, size = 9, color = "gray40"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),
    legend.position = "top",
    legend.title = element_text(face = "bold")
  )

print(plot_boxplot)

# 9. GRÁFICO 2: SCATTERPLOT COM PONTOS CONECTADOS (PARA CADA GENE)
plot_scatter <- ggplot(dados_zscore, aes(x = Gene, y = Zscore, color = Grupo, group = Amostra)) +
  
  geom_line(alpha = 0.3, size = 0.5) +
  geom_point(size = 2, alpha = 0.7) +
  
  # Linha de referência
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 0.8) +
  
  # Cores
  scale_color_manual(
    values = c("Doença Renal" = "#e41a1c", "MSC" = "#377eb8"),
    name = "Grupo"
  ) +
  
  # Facetas por gene
  facet_wrap(~Gene, scales = "free_y", ncol = 2) +
  
  # Labels
  labs(
    title = "Perfil de Z-score por Gene - Doença Renal vs MSC",
    subtitle = "Cada linha representa uma amostra | Comparação entre grupos",
    x = "Gene",
    y = "Z-score",
    caption = "Cada ponto é uma amostra | Linhas conectam amostras do mesmo gene"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
    plot.caption = element_text(hjust = 0.5, size = 9, color = "gray40"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.background = element_rect(fill = "lightgray", color = "white"),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "top"
  )

print(plot_scatter)

# 10. GRÁFICO 3: FACETADO POR DATASET
plot_facet_dataset <- ggplot(dados_zscore, aes(x = Gene, y = Zscore, fill = Grupo)) +
  
  geom_boxplot(alpha = 0.7, outlier.shape = NA, position = position_dodge(0.8)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", size = 0.8) +
  
  scale_fill_manual(
    values = c("Doença Renal" = "#e41a1c", "MSC" = "#377eb8"),
    name = "Grupo"
  ) +
  
  # Facetas por dataset
  facet_wrap(~Dataset, scales = "free_x", ncol = 2) +
  
  labs(
    title = "Comparação de Z-score - Visão por Dataset",
    subtitle = "Distribuição dos Z-scores em cada dataset separadamente",
    x = "Gene",
    y = "Z-score"
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    strip.background = element_rect(fill = "lightgray", color = "white"),
    strip.text = element_text(face = "bold", size = 11),
    legend.position = "top"
  )

print(plot_facet_dataset)

# 11. HEATMAP DOS Z-SCORES MÉDIOS POR GRUPO
zscore_medio <- dados_zscore %>%
  group_by(Gene, Grupo) %>%
  summarise(Zscore_medio = mean(Zscore, na.rm = TRUE), .groups = 'drop') %>%
  pivot_wider(names_from = Grupo, values_from = Zscore_medio) %>%
  column_to_rownames("Gene")

# Heatmap
library(pheatmap)
plot_heatmap_zscore <- pheatmap(
  zscore_medio,
  main = "Z-score Médio - Doença Renal vs MSC",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize = 12,
  fontsize_row = 11,
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  border_color = "gray80"
)

# 12. TABELA RESUMO DOS Z-SCORES
tabela_zscore <- dados_zscore %>%
  group_by(Gene, Grupo) %>%
  summarise(
    n = n(),
    Media_Z = mean(Zscore, na.rm = TRUE),
    Mediana_Z = median(Zscore, na.rm = TRUE),
    SD_Z = sd(Zscore, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  arrange(Gene, desc(Grupo))

cat("\n========================================\n")
cat("   TABELA RESUMO DOS Z-SCORES\n")
cat("========================================\n")
print(tabela_zscore)

# 13. SALVAR GRÁFICOS
ggsave("Zscore_Boxplot_Doenca_vs_MSC.png", plot_boxplot, width = 12, height = 8, dpi = 300)
ggsave("Zscore_Scatter_Facetado.png", plot_scatter, width = 14, height = 10, dpi = 300)
ggsave("Zscore_Boxplot_por_Dataset.png", plot_facet_dataset, width = 14, height = 10, dpi = 300)

# Salvar heatmap
png("Zscore_Heatmap_Medio.png", width = 10, height = 8, units = "in", res = 300)
plot_heatmap_zscore
dev.off()

# 14. EXPORTAR TABELAS
write.csv(tabela_zscore, "Resumo_Zscores_Genes_Destaque.csv", row.names = FALSE)
write.csv(dados_zscore, "Dados_Completos_Zscores_Genes_Destaque.csv", row.names = FALSE)

# 15. TESTE ESTATÍSTICO (Wilcoxon)
cat("\n========================================\n")
cat("   TESTES ESTATÍSTICOS (Wilcoxon)\n")
cat("   Doença Renal vs MSC para cada gene\n")
cat("========================================\n")

testes_wilcoxon <- dados_zscore %>%
  group_by(Gene) %>%
  summarise(
    p_valor = wilcox.test(Zscore[Grupo == "Doença Renal"], 
                          Zscore[Grupo == "MSC"])$p.value,
    .groups = 'drop'
  ) %>%
  mutate(
    significativo = ifelse(p_valor < 0.05, "Sim", "Não"),
    p_valor_ajustado = p.adjust(p_valor, method = "bonferroni")
  ) %>%
  arrange(p_valor)

print(testes_wilcoxon)

# Salvar testes
write.csv(testes_wilcoxon, "Testes_Wilcoxon_Zscores.csv", row.names = FALSE)

# 16. RELATÓRIO FINAL
cat("\n========================================\n")
cat("   RESUMO FINAL DA ANÁLISE\n")
cat("========================================\n")
cat("\n📊 Genes analisados:", length(genes_destaque))
cat("\n📊 Genes com diferença significativa (p < 0.05):", sum(testes_wilcoxon$significativo == "Sim"))
cat("\n📊 Genes com diferença significativa (p ajustado < 0.05):", sum(testes_wilcoxon$p_valor_ajustado < 0.05))

cat("\n\n✅ Arquivos gerados:\n")
cat("   - Zscore_Boxplot_Doenca_vs_MSC.png\n")
cat("   - Zscore_Scatter_Facetado.png\n")
cat("   - Zscore_Boxplot_por_Dataset.png\n")
cat("   - Zscore_Heatmap_Medio.png\n")
cat("   - Resumo_Zscores_Genes_Destaque.csv\n")
cat("   - Dados_Completos_Zscores_Genes_Destaque.csv\n")
cat("   - Testes_Wilcoxon_Zscores.csv\n")

# ======================================================
# GRÁFICO DE Z-SCORE - GENES EM DESTAQUE
# EXATAMENTE COMO NO SCRIPT ORIGINAL
# ======================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# Preparar dados conjuntos (assumindo que você já tem o objeto dados_conjuntos)
# Se não tiver, use o código abaixo para criar:

# Genes em destaque
genes_selecionados <- medias_genes %>% dplyr::filter(destaque == TRUE) %>% pull(SYMBOL)

# Preparar dados (se ainda não tiver o dados_conjuntos)
dados_conjuntos <- bind_rows(
  z_gene_gse1[genes_selecionados[genes_selecionados %in% rownames(z_gene_gse1)], ] %>%
    as.data.frame() %>% rownames_to_column("Gene") %>%
    pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
    mutate(Dataset = "GSE1"),
  
  z_gene_gse2[genes_selecionados[genes_selecionados %in% rownames(z_gene_gse2)], ] %>%
    as.data.frame() %>% rownames_to_column("Gene") %>%
    pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
    mutate(Dataset = "GSE2"),
  
  z_gene_gse3[genes_selecionados[genes_selecionados %in% rownames(z_gene_gse3)], ] %>%
    as.data.frame() %>% rownames_to_column("Gene") %>%
    pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
    mutate(Dataset = "GSE3"),
  
  z_gene_gse4[genes_selecionados[genes_selecionados %in% rownames(z_gene_gse4)], ] %>%
    as.data.frame() %>% rownames_to_column("Gene") %>%
    pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
    mutate(Dataset = "GSE4")
)

# Adicionar grupos
grupos_map <- data.frame(
  Amostra = c(colnames(z_gene_gse1), colnames(z_gene_gse2), colnames(z_gene_gse3), colnames(z_gene_gse4)),
  Grupo = c(grupos_gse1, grupos_gse2, grupos_gse3, grupos_gse4)
)

dados_conjuntos <- dados_conjuntos %>%
  left_join(grupos_map, by = "Amostra") %>%
  mutate(
    Grupo_Unificado = ifelse(Grupo == "MSC", "MSC", "Doença Renal")
  )

# ======================================================
# GRÁFICO IGUAL AO SEU SCRIPT ORIGINAL
# ======================================================

# Método com posições deslocadas no eixo X
dados_scatter_separado <- dados_conjuntos %>%
  mutate(
    # Criar posições X separadas para cada grupo
    Posicao_X = case_when(
      Grupo_Unificado == "Doença Renal" ~ as.numeric(factor(Gene)) - 0.2,
      Grupo_Unificado == "MSC" ~ as.numeric(factor(Gene)) + 0.2
    ),
    Gene_Posicao = factor(Gene, levels = unique(Gene))
  )

# GRÁFICO FINAL - EXATAMENTE COMO NO SEU SCRIPT
scatterplot_separado_x <- ggplot(dados_scatter_separado, 
                                 aes(x = Posicao_X, y = Zscore, 
                                     color = Grupo_Unificado, shape = Grupo_Unificado)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_jitter(width = 0.05, height = 0, size = 3, alpha = 0.8) +
  
  # Linhas verticais para separar visualmente os genes
  geom_vline(xintercept = 1:length(levels(dados_scatter_separado$Gene_Posicao)) + 0.5,
             linetype = "dotted", color = "gray80", alpha = 0.5) +
  
  scale_color_manual(
    values = c("MSC" = "red", "Doença Renal" = "blue"),
    labels = c("MSC" = "MSC", "Doença Renal" = "Doença Renal")
  ) +
  
  scale_shape_manual(
    values = c("MSC" = 17, "Doença Renal" = 16),  # 17 = triângulo, 16 = círculo
    labels = c("MSC" = "MSC", "Doença Renal" = "Doença Renal")
  ) +
  
  scale_x_continuous(
    breaks = 1:length(levels(dados_scatter_separado$Gene_Posicao)),
    labels = levels(dados_scatter_separado$Gene_Posicao),
    name = NULL
  ) +
  
  labs(
    y = "Z-score de Expressão",
    color = "Grupo",
    shape = "Grupo"
  ) +
  
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    legend.position = "right"
  )

# Exibir gráfico
print(scatterplot_separado_x)

# Salvar
ggsave("Zscore_Doenca_Renal_vs_MSC.png", scatterplot_separado_x, width = 12, height = 7, dpi = 300)