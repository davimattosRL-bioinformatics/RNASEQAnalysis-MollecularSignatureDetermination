library(BiocManager)
BiocManager::install("biomaRt")
install.packages("BioVenn")
library(BioVenn)
DEGSall <- draw.venn(list_x = GSE11.25$SYMBOL,list_y = GSE21.25$SYMBOL,list_z = GSE31.25$SYMBOL, title=NA, subtitle=NA,xtitle=NA,ytitle=NA,ztitle=NA)
DEGSCommon <- as.data.frame(DEGSCommon)

DEGSCommon <- c(GSE11.25$SYMBOL)
# Versão com mais informações e formatação
library(dplyr)
BiocManager::install("openxlsx")
library(openxlsx)

BiocManager::install("tidyr")
library(tidyr)
# Carregar dados
GSE11.25 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE1/GSE1DEG_LFC1.25.csv")
GSE21.25 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE2/GSE2DEG_LFC1.25.csv")
GSE31.25 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE3/GSE3DEG_LFC1.25.csv")
GSE41.25 <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE5/GSE4DEG_LFC1.25.csv")
# Adicionar identificadores de dataset
GSE11.25$Dataset <- "GSE1"
GSE21.25$Dataset <- "GSE2"
GSE31.25$Dataset <- "GSE3"
GSE41.25$Dataset <- "GSE4"

# Juntar todos os dados
all_data <- bind_rows(GSE11.25, GSE21.25, GSE31.25,GSE41.25)

# Script adaptado para 4 datasets (Diagrama de Venn + Tabela Master)

# 1. IDENTIFICAR SOBREPOSIÇÕES ENTRE 4 DATASETS
GSE1_genes <- unique(GSE11.25$SYMBOL)
GSE2_genes <- unique(GSE21.25$SYMBOL)
GSE3_genes <- unique(GSE31.25$SYMBOL)
GSE4_genes <- unique(GSE41.25$SYMBOL)  # Novo dataset

# Combinações de 2 datasets
xy_only <- intersect(GSE1_genes, GSE2_genes) %>% setdiff(union(GSE3_genes, GSE4_genes))
xz_only <- intersect(GSE1_genes, GSE3_genes) %>% setdiff(union(GSE2_genes, GSE4_genes))
xw_only <- intersect(GSE1_genes, GSE4_genes) %>% setdiff(union(GSE2_genes, GSE3_genes))
yz_only <- intersect(GSE2_genes, GSE3_genes) %>% setdiff(union(GSE1_genes, GSE4_genes))
yw_only <- intersect(GSE2_genes, GSE4_genes) %>% setdiff(union(GSE1_genes, GSE3_genes))
zw_only <- intersect(GSE3_genes, GSE4_genes) %>% setdiff(union(GSE1_genes, GSE2_genes))

# Combinações de 3 datasets
xyz_only <- Reduce(intersect, list(GSE1_genes, GSE2_genes, GSE3_genes)) %>% setdiff(GSE4_genes)
xyw_only <- Reduce(intersect, list(GSE1_genes, GSE2_genes, GSE4_genes)) %>% setdiff(GSE3_genes)
xzw_only <- Reduce(intersect, list(GSE1_genes, GSE3_genes, GSE4_genes)) %>% setdiff(GSE2_genes)
yzw_only <- Reduce(intersect, list(GSE2_genes, GSE3_genes, GSE4_genes)) %>% setdiff(GSE1_genes)

# Combinação de todos os 4 datasets
xyzw_all <- Reduce(intersect, list(GSE1_genes, GSE2_genes, GSE3_genes, GSE4_genes))

# Genes únicos em cada dataset
GSE1_unique <- setdiff(GSE1_genes, union(union(GSE2_genes, GSE3_genes), GSE4_genes))
GSE2_unique <- setdiff(GSE2_genes, union(union(GSE1_genes, GSE3_genes), GSE4_genes))
GSE3_unique <- setdiff(GSE3_genes, union(union(GSE1_genes, GSE2_genes), GSE4_genes))
GSE4_unique <- setdiff(GSE4_genes, union(union(GSE1_genes, GSE2_genes), GSE3_genes))

# 2. FUNÇÃO PARA MARCAR PRESENÇA NOS DATASETS
mark_presence <- function(gene) {
  presence <- c(
    GSE1 = gene %in% GSE1_genes,
    GSE2 = gene %in% GSE2_genes, 
    GSE3 = gene %in% GSE3_genes,
    GSE4 = gene %in% GSE4_genes
  )
  return(paste(names(presence)[presence], collapse = "+"))
}

# 3. CRIAR TABELA MASTER PARA 4 DATASETS
master_table <- data.frame()

# Função para adicionar grupos à tabela master
add_group_to_master <- function(genes, group_name) {
  if (length(genes) > 0) {
    group_df <- data.frame(SYMBOL = genes)
    group_df$Overlap_Group <- group_name
    group_df$Present_In <- sapply(group_df$SYMBOL, mark_presence)
    return(group_df)
  }
  return(data.frame())
}

# Adicionar todos os grupos à tabela
groups <- list(
  list(genes = GSE1_unique, name = "GSE1_unique"),
  list(genes = GSE2_unique, name = "GSE2_unique"),
  list(genes = GSE3_unique, name = "GSE3_unique"),
  list(genes = GSE4_unique, name = "GSE4_unique"),
  list(genes = xy_only, name = "GSE1_GSE2_only"),
  list(genes = xz_only, name = "GSE1_GSE3_only"),
  list(genes = xw_only, name = "GSE1_GSE4_only"),
  list(genes = yz_only, name = "GSE2_GSE3_only"),
  list(genes = yw_only, name = "GSE2_GSE4_only"),
  list(genes = zw_only, name = "GSE3_GSE4_only"),
  list(genes = xyz_only, name = "GSE1_GSE2_GSE3_only"),
  list(genes = xyw_only, name = "GSE1_GSE2_GSE4_only"),
  list(genes = xzw_only, name = "GSE1_GSE3_GSE4_only"),
  list(genes = yzw_only, name = "GSE2_GSE3_GSE4_only"),
  list(genes = xyzw_all, name = "All_Four")
)

for (group in groups) {
  master_table <- bind_rows(master_table, 
                            add_group_to_master(group$genes, group$name))
}

# 4. ADICIONAR DADOS DE EXPRESSÃO DIFERENCIAL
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

# 5. RESUMO ESTATÍSTICO
summary_df <- data.frame(
  Grupo = c(
    "GSE1_unique", "GSE2_unique", "GSE3_unique", "GSE4_unique",
    "GSE1_GSE2_only", "GSE1_GSE3_only", "GSE1_GSE4_only",
    "GSE2_GSE3_only", "GSE2_GSE4_only", "GSE3_GSE4_only",
    "GSE1_GSE2_GSE3_only", "GSE1_GSE2_GSE4_only",
    "GSE1_GSE3_GSE4_only", "GSE2_GSE3_GSE4_only",
    "All_Four"
  ),
  Genes = c(
    length(GSE1_unique), length(GSE2_unique), 
    length(GSE3_unique), length(GSE4_unique),
    length(xy_only), length(xz_only), length(xw_only),
    length(yz_only), length(yw_only), length(zw_only),
    length(xyz_only), length(xyw_only),
    length(xzw_only), length(yzw_only),
    length(xyzw_all)
  ),
  Descricao = c(
    "Apenas GSE1", "Apenas GSE2", "Apenas GSE3", "Apenas GSE4",
    "GSE1 e GSE2 apenas", "GSE1 e GSE3 apenas", "GSE1 e GSE4 apenas",
    "GSE2 e GSE3 apenas", "GSE2 e GSE4 apenas", "GSE3 e GSE4 apenas",
    "GSE1, GSE2 e GSE3 apenas", "GSE1, GSE2 e GSE4 apenas",
    "GSE1, GSE3 e GSE4 apenas", "GSE2, GSE3 e GSE4 apenas",
    "Todos os 4 datasets"
  )
)

# 6. EXPORTAR RESULTADOS
library(openxlsx)

# Criar lista de abas para o Excel
excel_list <- list(
  "Todos_Genes" = final_table,
  "Resumo" = summary_df,
  "GSE1_unique" = final_table %>% filter(Overlap_Group == "GSE1_unique"),
  "GSE2_unique" = final_table %>% filter(Overlap_Group == "GSE2_unique"),
  "GSE3_unique" = final_table %>% filter(Overlap_Group == "GSE3_unique"),
  "GSE4_unique" = final_table %>% filter(Overlap_Group == "GSE4_unique"),
  "GSE1_GSE2_only" = final_table %>% filter(Overlap_Group == "GSE1_GSE2_only"),
  "GSE1_GSE3_only" = final_table %>% filter(Overlap_Group == "GSE1_GSE3_only"),
  "GSE1_GSE4_only" = final_table %>% filter(Overlap_Group == "GSE1_GSE4_only"),
  "GSE2_GSE3_only" = final_table %>% filter(Overlap_Group == "GSE2_GSE3_only"),
  "GSE2_GSE4_only" = final_table %>% filter(Overlap_Group == "GSE2_GSE4_only"),
  "GSE3_GSE4_only" = final_table %>% filter(Overlap_Group == "GSE3_GSE4_only"),
  "GSE1_GSE2_GSE3" = final_table %>% filter(Overlap_Group == "GSE1_GSE2_GSE3_only"),
  "GSE1_GSE2_GSE4" = final_table %>% filter(Overlap_Group == "GSE1_GSE2_GSE4_only"),
  "GSE1_GSE3_GSE4" = final_table %>% filter(Overlap_Group == "GSE1_GSE3_GSE4_only"),
  "GSE2_GSE3_GSE4" = final_table %>% filter(Overlap_Group == "GSE2_GSE3_GSE4_only"),
  "All_Four" = final_table %>% filter(Overlap_Group == "All_Four")
)

# Salvar arquivo Excel
write.xlsx(excel_list, "Genes_Sobrepostos_4_Datasets.xlsx")

# 7. VISUALIZAÇÃO - DIAGRAMA DE VENN (OPCIONAL)
# Instalar se necessário: install.packages("VennDiagram") ou install.packages("ggVennDiagram")

# Opção 1: Usando VennDiagram
if (requireNamespace("VennDiagram", quietly = TRUE)) {
  library(VennDiagram)
  
  venn.plot <- venn.diagram(
    x = list(
      GSE1 = GSE1_genes,
      GSE3 = GSE3_genes,
      GSE4 = GSE4_genes
    ),
    filename = NULL,
    category.names = c("GSE1", "GSE3", "GSE4"),
    fill = c("#E69F00", "#009E73", "#F0E442"),
    alpha = 0.5,
    cex = 1.5,
    cat.cex = 1.5,
    cat.dist = 0.08,
    margin = 0.1
  )
  
  grid.newpage()
  grid.draw(venn.plot)
  
  # Salvar como imagem
  png("VennDiagram_4_Datasets.png", width = 800, height = 800)
  grid.draw(venn.plot)
  dev.off()
}

# Opção 2: Usando ggVennDiagram (mais moderna)
if (requireNamespace("ggVennDiagram", quietly = TRUE)) {
  library(ggVennDiagram)
  library(ggplot2)
  
  venn_data <- list(
    GSE1 = GSE1_genes,
    GSE2 = GSE2_genes,
    GSE3 = GSE3_genes,
    GSE4 = GSE4_genes
  )
  
  p <- ggVennDiagram(venn_data, label_alpha = 0) +
    scale_fill_gradient(low = "white", high = "red") +
    theme(legend.position = "none") +
    ggtitle("Sobreposição de DEGs entre 4 datasets")
  
  print(p)
  ggsave("VennDiagram_gg_4_Datasets.png", p, width = 10, height = 8)
}

# 8. RELATÓRIO FINAL
cat("\n=== RESUMO DA ANÁLISE DE 4 DATASETS ===\n")
cat(sprintf("Total de genes únicos GSE1: %d\n", length(GSE1_unique)))
cat(sprintf("Total de genes únicos GSE2: %d\n", length(GSE2_unique)))
cat(sprintf("Total de genes únicos GSE3: %d\n", length(GSE3_unique)))
cat(sprintf("Total de genes únicos GSE4: %d\n", length(GSE4_unique)))
cat(sprintf("Genes compartilhados por 2 datasets: %d combinações\n", 
            nrow(summary_df %>% filter(grepl("_only$", Grupo)))))
cat(sprintf("Genes compartilhados por 3 datasets: %d combinações\n",
            nrow(summary_df %>% filter(grepl("_only$", Grupo) & grepl("GSE1_GSE2_GSE3|GSE1_GSE2_GSE4|GSE1_GSE3_GSE4|GSE2_GSE3_GSE4", Grupo)))))
cat(sprintf("Genes compartilhados por todos os 4 datasets: %d\n", length(xyzw_all)))
cat(sprintf("Total de genes na análise: %d\n", nrow(final_table)))
cat("\n✅ Análise completa exportada em 'Genes_Sobrepostos_4_Datasets.xlsx'\n")


library(ggplot2)
library(dplyr)
library(tidyr)
############ PARTE ANTIGA
# Genes selecionados
genes_selecionados <- c("Pak3", "Ccl12", "Tnn", "Gjd2")


# Combinar dados dos 3 datasets
dados_combinados <- bind_rows(
  GSE11.25 %>% 
    filter(SYMBOL %in% genes_selecionados) %>%
    select(SYMBOL, log2FoldChange) %>%
    mutate(Dataset = "GSE1"),
  
  GSE21.25 %>% 
    filter(SYMBOL %in% genes_selecionados) %>%
    select(SYMBOL, log2FoldChange) %>%
    mutate(Dataset = "GSE2"),
  
  GSE31.25 %>% 
    filter(SYMBOL %in% genes_selecionados) %>%
    select(SYMBOL, log2FoldChange) %>%
    mutate(Dataset = "GSE3")
)

# Verificar se todos os genes foram encontrados
cat("Genes encontrados por dataset:\n")
print(table(dados_combinados$Dataset, dados_combinados$SYMBOL))

# Gráfico de linhas
ggplot(dados_combinados, aes(x = SYMBOL, y = log2FoldChange, color = Dataset, group = Dataset)) +
  geom_line(size = 1.2, alpha = 0.8) +
  geom_point(size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray", size = 0.8) +
  labs(
    title = "",
    subtitle = "",
    x = "Gene",
    y = "Log2 Fold Change",
    color = "Dataset"
  ) +
  scale_color_manual(values = c("GSE1" = "#E41A1C", "GSE2" = "#377EB8", "GSE3" = "#4DAF4A")) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 12),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
    legend.position = "top"
  )+theme_classic()
########### PARTE NOVA DA EXPRESSÃO EM CADA DATASET:
# ========================================================
# GRÁFICO DE PERFIL DE EXPRESSÃO PARA GENES SELECIONADOS - 4 DATASETS
# ========================================================

# Genes selecionados (exemplo - ajuste conforme sua análise)
genes_selecionados <- c("Serpina1d", "Slc22a13", "Nccrp1", "C8a","Kcng1","Car5a","Akr1c18")
genes_selecionados <- c('Snrpg',
'Kng2',
'Slc6a12',
'Tacstd2',
'Rps27',
'Defb29',
'Slc12a1',
'Wdr86',
'Lif')

genes_selecionados <- c('Ces1d',
'Ces1e',
'Lrrc66',
'Pcsk6',
'Ppp1r1a',
'Prox1',
'Slc22a13',
'Tmem207')


# 1. COMBINAR DADOS DOS 4 DATASETS
dados_combinados <- bind_rows(
  GSE11.25 %>% 
    filter(SYMBOL %in% genes_selecionados) %>%
    select(SYMBOL, log2FoldChange, padj) %>%
    mutate(Dataset = "GSE1",
           Dataset_num = 1),
  
  GSE21.25 %>% 
    filter(SYMBOL %in% genes_selecionados) %>%
    select(SYMBOL, log2FoldChange, padj) %>%
    mutate(Dataset = "GSE2",
           Dataset_num = 2),
  
  GSE31.25 %>% 
    filter(SYMBOL %in% genes_selecionados) %>%
    select(SYMBOL, log2FoldChange, padj) %>%
    mutate(Dataset = "GSE3",
           Dataset_num = 3),
  
  GSE41.25 %>% 
    filter(SYMBOL %in% genes_selecionados) %>%
    select(SYMBOL, log2FoldChange, padj) %>%
    mutate(Dataset = "GSE4",
           Dataset_num = 4)
)

# 2. VERIFICAR GENES ENCONTRADOS
cat("========================================\n")
cat("VERIFICAÇÃO DE GENES POR DATASET:\n")
cat("========================================\n")

# Tabela de presença/ausência
presenca_matrix <- table(dados_combinados$Dataset, dados_combinados$SYMBOL)
print(presenca_matrix)

# Genes não encontrados em nenhum dataset
genes_encontrados <- unique(dados_combinados$SYMBOL)
genes_nao_encontrados <- setdiff(genes_selecionados, genes_encontrados)

if(length(genes_nao_encontrados) > 0) {
  cat("\n⚠️  GENES NÃO ENCONTRADOS:\n")
  print(genes_nao_encontrados)
} else {
  cat("\n✅ Todos os genes foram encontrados em pelo menos um dataset!\n")
}

# 3. GRÁFICO 1: VERSÃO CLÁSSICA (LINHAS + PONTOS)
library(ggplot2)

# Definir paleta de cores para 4 datasets
cores_4_datasets <- c("GSE1" = "#E41A1C",  # Vermelho
                      "GSE2" = "#377EB8",  # Azul
                      "GSE3" = "#4DAF4A",  # Verde
                      "GSE4" = "#984EA3")  # Roxo

p1 <- ggplot(dados_combinados, aes(x = SYMBOL, y = log2FoldChange, 
                                   color = Dataset, group = Dataset)) +
  geom_line(size = 1.2, alpha = 0.8) +
  geom_point(size = 3.5, alpha = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray30", size = 0.8) +
  
  # Adicionar linhas de referência para |log2FC| > 1 (comummente usado como cutoff)
  geom_hline(yintercept = 1, linetype = "dotted", color = "gray50", alpha = 0.5, size = 0.5) +
  geom_hline(yintercept = -1, linetype = "dotted", color = "gray50", alpha = 0.5, size = 0.5) +
  
  labs(
    title = "Perfil de Expressão Diferencial - Genes Selecionados",
    subtitle = "Comparação entre 4 datasets independentes",
    x = "Gene",
    y = "Log2 Fold Change",
    color = "Dataset",
    caption = "Linha pontilhada = |log2FC| = 1"
  ) +
  
  scale_color_manual(values = cores_4_datasets) +
  
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "gray40"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 12, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.title = element_text(face = "bold"),
    legend.position = "top",
    legend.title = element_text(face = "bold"),
    legend.text = element_text(size = 11),
    plot.caption = element_text(hjust = 0.5, size = 9, color = "gray40")
  )

print(p1)

# 4. GRÁFICO 2: VERSÃO FACETADA (cada gene em seu próprio painel)
p2 <- ggplot(dados_combinados, aes(x = factor(Dataset_num), y = log2FoldChange, 
                                   fill = Dataset)) +
  geom_bar(stat = "identity", position = position_dodge(0.9), alpha = 0.8) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray30") +
  geom_hline(yintercept = 1, linetype = "dotted", color = "gray50", alpha = 0.5) +
  geom_hline(yintercept = -1, linetype = "dotted", color = "gray50", alpha = 0.5) +
  
  facet_wrap(~SYMBOL, scales = "free_x", ncol = 2) +
  
  labs(
    title = "Expressão Diferencial por Gene e Dataset",
    subtitle = "Barras = Log2FC | Cores = Datasets",
    x = "Dataset",
    y = "Log2 Fold Change",
    fill = "Dataset"
  ) +
  
  scale_fill_manual(values = cores_4_datasets) +
  scale_x_discrete(labels = c("1" = "GSE1", "2" = "GSE2", "3" = "GSE3", "4" = "GSE4")) +
  
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "gray40"),
    axis.text.x = element_text(angle = 0, size = 10),
    axis.text.y = element_text(size = 10),
    strip.background = element_rect(fill = "gray95"),
    strip.text = element_text(face = "bold", size = 12),
    legend.position = "bottom"
  )

print(p2)

# 5. GRÁFICO 3: HEATMAP SIMPLES DE LOG2FC
library(reshape2)
library(pheatmap)

# Criar matriz para heatmap
heatmap_matrix <- dados_combinados %>%
  dplyr::select(SYMBOL, Dataset, log2FoldChange) %>%
  tidyr::spread(key = Dataset, value = log2FoldChange) %>%
  column_to_rownames("SYMBOL")

# Preencher NAs com 0 (gene não significativo/não detectado)
heatmap_matrix[is.na(heatmap_matrix)] <- 0

p3 <- pheatmap(
  heatmap_matrix,
  main = "Heatmap de Log2FC - Genes Selecionados",
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize = 12,
  fontsize_row = 12,
  fontsize_col = 12,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  border_color = "gray80"
)

# 6. GRÁFICO 4: VERSÃO ALTERNATIVA COM PONTOS CONECTADOS (mais clean)
p4 <- ggplot(dados_combinados, aes(x = Dataset_num, y = log2FoldChange, 
                                   color = SYMBOL, group = SYMBOL)) +
  geom_line(size = 1.2, alpha = 0.7) +
  geom_point(size = 4, alpha = 0.9) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  
  labs(
    title = "Trajetória da Expressão Diferencial entre Datasets",
    subtitle = "Cada linha representa um gene",
    x = "Dataset",
    y = "Log2 Fold Change",
    color = "Gene"
  ) +
  
  scale_x_continuous(breaks = 1:4, labels = c("GSE1", "GSE2", "GSE3", "GSE4")) +
  scale_color_brewer(palette = "Set1") +
  
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle = element_text(hjust = 0.5, size = 12, color = "gray40"),
    legend.position = "right",
    legend.title = element_text(face = "bold")
  )

print(p4)

# 7. TABELA RESUMO PARA EXPORTAÇÃO
tabela_resumo <- dados_combinados %>%
  group_by(SYMBOL) %>%
  summarise(
    n_datasets = n_distinct(Dataset),
    datasets_presentes = paste(sort(unique(Dataset)), collapse = ", "),
    media_log2fc = mean(log2FoldChange, na.rm = TRUE),
    sd_log2fc = sd(log2FoldChange, na.rm = TRUE),
    min_log2fc = min(log2FoldChange, na.rm = TRUE),
    max_log2fc = max(log2FoldChange, na.rm = TRUE),
    media_abs_log2fc = mean(abs(log2FoldChange), na.rm = TRUE),
    consistente = ifelse(all(log2FoldChange > 0) | all(log2FoldChange < 0), "Sim", "Não"),
    .groups = 'drop'
  ) %>%
  arrange(desc(media_abs_log2fc))

cat("\n========================================\n")
cat("TABELA RESUMO - GENES SELECIONADOS:\n")
cat("========================================\n")
print(tabela_resumo)

# 8. SALVAR GRÁFICOS (opcional)
ggsave("lineplot_genes_selecionados_4_datasets.png", p1, width = 12, height = 8, dpi = 300)
ggsave("barplot_facetado_4_datasets.png", p2, width = 12, height = 10, dpi = 300)
ggsave("trajetoria_genes_4_datasets.png", p4, width = 10, height = 7, dpi = 300)

# Salvar tabela resumo
write.csv(tabela_resumo, "resumo_genes_selecionados_4_datasets.csv", row.names = FALSE)

cat("\n✅ Análise concluída! 4 gráficos gerados e tabela exportada.\n")


###### PARTE NOVA ###################################### DO GRÁFICO DE VALORES ABSOLUTOS DE FC E PADJ
# GRÁFICO EXPLORATÓRIO PARA SELEÇÃO DE GENES COMUNS EM 4 DATASETS

# 1. FUNÇÃO PARA CALCULAR ESTATÍSTICAS DE SOBREPOSIÇÃO
calcular_estatisticas_sobreposicao <- function() {
  
  # Combinar dados dos 4 datasets
  dados_combinados <- bind_rows(
    GSE11.25 %>% dplyr::select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE1"),
    GSE21.25 %>% dplyr::select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE2"), 
    GSE31.25 %>% dplyr::select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE3"),
    GSE41.25 %>% dplyr::select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE4")  # Novo
  )
  
  # 1. Calcular estatísticas básicas por gene
  stats_genes <- dados_combinados %>%
    group_by(SYMBOL) %>%
    summarise(
      n_datasets = n_distinct(Dataset),  # Em quantos datasets aparece
      
      # Médias das métricas
      media_abs_log2fc = mean(abs(log2FoldChange), na.rm = TRUE),
      media_log2fc = mean(log2FoldChange, na.rm = TRUE),
      media_padj = mean(padj, na.rm = TRUE),
      
      # Valores extremos (mais significativos)
      min_padj = min(padj, na.rm = TRUE),
      max_abs_log2fc = max(abs(log2FoldChange), na.rm = TRUE),
      
      # Coerência de sinal (todos no mesmo sentido?)
      sinal_positivo = sum(log2FoldChange > 0, na.rm = TRUE),
      sinal_negativo = sum(log2FoldChange < 0, na.rm = TRUE),
      coerencia_sinal = ifelse(sinal_positivo == 0 | sinal_negativo == 0, "Consistente", "Misto"),
      
      # Lista de datasets onde aparece
      datasets = paste(sort(unique(Dataset)), collapse = "+"),
      
      .groups = 'drop'
    ) %>%
    dplyr::filter(!is.na(media_abs_log2fc) & !is.na(media_padj))
  
  # 2. Adicionar categorias de sobreposição
  stats_genes <- stats_genes %>%
    mutate(
      # Categoria baseada no número de datasets
      categoria_n = case_when(
        n_datasets == 1 ~ "Único",
        n_datasets == 2 ~ "2 Datasets",
        n_datasets == 3 ~ "3 Datasets", 
        n_datasets == 4 ~ "4 Datasets"
      ),
      
      # Score para ordenação (prioriza genes em múltiplos datasets com boa significância)
      score_selecao = (n_datasets/4) * (1/media_padj) * media_abs_log2fc,
      
      # Flag para genes promissores (critérios ajustáveis)
      potencial = case_when(
        n_datasets >= 2 & media_abs_log2fc > 1 & media_padj < 0.05 ~ "Alto Potencial",
        n_datasets >= 2 & media_abs_log2fc > 0.5 & media_padj < 0.1 ~ "Potencial Moderado",
        TRUE ~ "Baixo Potencial"
      )
    )
  
  return(stats_genes)
}

# 2. CALCULAR ESTATÍSTICAS
dados_stats <- calcular_estatisticas_sobreposicao()

# Verificar os top genes
cat("=== TOP 20 GENES PARA SELEÇÃO ===\n")
top_genes <- dados_stats %>%
  arrange(desc(score_selecao)) %>%
  slice_head(n = 20) %>%
  dplyr::select(SYMBOL, n_datasets, datasets, media_abs_log2fc, media_padj, potencial)

print(top_genes)

# 3. GRÁFICO 1: VISÃO GERAL DE SOBREPOSIÇÃO VS SIGNIFICÂNCIA
library(ggplot2)
library(ggrepel)

dados_stats_filtered <- dados_stats %>% dplyr::filter(n_datasets > 1)

p1 <- ggplot(dados_stats_filtered, aes(x = media_abs_log2fc, y = -log10(media_padj), 
                              color = categoria_n, size = 1)) +
  geom_point(alpha = 0.6) +
  geom_text_repel(
    data = dados_stats_filtered %>% 
      dplyr::filter(media_abs_log2fc>4),
    aes(label = SYMBOL),
    size = 3.5,
    box.padding = 0.5,
    max.overlaps = 20
  ) +
  scale_color_manual(values = c(
    "Único" = "gray70",
    "2 Datasets" = "deepskyblue",
    "3 Datasets" = "steelblue",
    "4 Datasets" = "navy"
  )) +
  scale_size_continuous(range = c(1, 4), breaks = c(1, 2, 3, 4)) +
  labs(
    x = "Média do Valor Absoluto do Log2FoldChange",
    y = "-log10(Média do p-valor ajustado)",
    color = "Sobreposição",
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  ) +
  guides(color = guide_legend(override.aes = list(size = 3)))

print(p1)

# 4. GRÁFICO 2: DISTRIBUIÇÃO POR NÚMERO DE DATASETS
p2 <- dados_stats %>%
  filter(n_datasets > 1) %>%  # Focar em genes comuns
  ggplot(aes(x = factor(n_datasets), y = media_abs_log2fc, fill = factor(n_datasets))) +
  geom_violin(alpha = 0.7) +
  geom_boxplot(width = 0.2, alpha = 0.8) +
  geom_jitter(data = filter(dados_stats, n_datasets > 1 & potencial == "Alto Potencial"),
              color = "red", size = 2, alpha = 0.7, width = 0.1) +
  scale_fill_brewer(palette = "Blues") +
  labs(
    title = "Distribuição de |Log2FC| por Número de Datasets",
    subtitle = "Pontos vermelhos = Genes de Alto Potencial",
    x = "Número de Datasets",
    y = "Média do |Log2FoldChange|"
  ) +
  theme_minimal() +
  theme(legend.position = "none")

print(p2)

# 5. GRÁFICO 3: HEATMAP DE CORRELAÇÃO DE SINAIS (opcional)
library(reshape2)

# Criar matriz de sinais por dataset
if (nrow(dados_stats) > 0) {
  sinais_df <- bind_rows(
    GSE11.25 %>% select(SYMBOL, log2FoldChange) %>% mutate(Dataset = "GSE1"),
    GSE21.25 %>% select(SYMBOL, log2FoldChange) %>% mutate(Dataset = "GSE2"),
    GSE31.25 %>% select(SYMBOL, log2FoldChange) %>% mutate(Dataset = "GSE3"),
    GSE41.25 %>% select(SYMBOL, log2FoldChange) %>% mutate(Dataset = "GSE4")
  ) %>%
    spread(key = Dataset, value = log2FoldChange) %>%
    column_to_rownames("SYMBOL")
  
  # Apenas para genes comuns em pelo menos 2 datasets
  genes_comuns <- dados_stats %>% filter(n_datasets >= 2) %>% pull(SYMBOL)
  sinais_comuns <- sinais_df[rownames(sinais_df) %in% genes_comuns, ]
  sinais_comuns <- sinais_comuns[complete.cases(sinais_comuns), ]
  
  if (nrow(sinais_comuns) > 10) {
    # Calcular correlação
    cor_matrix <- cor(sinais_comuns, use = "pairwise.complete.obs")
    
    library(pheatmap)
    pheatmap(
      cor_matrix,
      main = "Correlação de Sinais de Log2FC entre Datasets",
      color = colorRampPalette(c("blue", "white", "red"))(100),
      display_numbers = TRUE,
      number_format = "%.2f",
      fontsize = 10
    )
  }
}

# 6. TABELA INTERATIVA PARA SELEÇÃO
cat("\n=== TABELA PARA SELEÇÃO DE GENES ===\n")
cat("Use estes critérios sugeridos:\n")
cat("1. Presente em ≥ 2 datasets\n")
cat("2. Média |Log2FC| > 0.5\n") 
cat("3. Média padj < 0.1\n")
cat("4. Sinal consistente (todos positivos ou todos negativos)\n\n")

genes_recomendados <- dados_stats %>%
  dplyr::filter(
    n_datasets >= 2,
    media_abs_log2fc > 0.5,
    media_padj < 0.1,
    coerencia_sinal == "Consistente"
  ) %>%
  arrange(desc(score_selecao)) %>%
  dplyr::select(
    SYMBOL, n_datasets, datasets, 
    media_log2fc, media_abs_log2fc, media_padj,
    coerencia_sinal, score_selecao, potencial
  )

cat("Genes recomendados para seleção:", nrow(genes_recomendados), "\n")
print(genes_recomendados %>% slice_head(n = 20))

# 7. EXPORTAR RESULTADOS PARA SELEÇÃO
write.csv(dados_stats, "genes_overlap_stats_4_datasets.csv", row.names = FALSE)
write.csv(genes_recomendados, "genes_recomendados_selecao.csv", row.names = FALSE)

# 8. FUNÇÃO PARA VISUALIZAR GENES ESPECÍFICOS
visualizar_gene <- function(gene_symbol) {
  gene_data <- bind_rows(
    GSE11.25 %>% dplyr::filter(SYMBOL == gene_symbol) %>% mutate(Dataset = "GSE1"),
    GSE21.25 %>% dplyr::filter(SYMBOL == gene_symbol) %>% mutate(Dataset = "GSE2"),
    GSE31.25 %>% dplyr::filter(SYMBOL == gene_symbol) %>% mutate(Dataset = "GSE3"),
    GSE41.25 %>% dplyr::filter(SYMBOL == gene_symbol) %>% mutate(Dataset = "GSE4")
  )
  
  if (nrow(gene_data) == 0) {
    cat("Gene não encontrado nos datasets.\n")
    return(NULL)
  }
  
  cat(sprintf("\n=== DADOS PARA %s ===\n", gene_symbol))
  print(gene_data)
  
  # Gráfico de barras
  p <- ggplot(gene_data, aes(x = Dataset, y = log2FoldChange, fill = padj < 0.05)) +
    geom_bar(stat = "identity") +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    scale_fill_manual(values = c("FALSE" = "gray70", "TRUE" = "steelblue")) +
    labs(
      title = paste("Expressão Diferencial de", gene_symbol),
      subtitle = paste("Presente em", nrow(gene_data), "dataset(s)"),
      x = "Dataset",
      y = "Log2FoldChange"
    ) +
    theme_minimal() +
    theme(legend.position = "top")
  
  print(p)
  
  return(gene_data)
}

# 9. EXEMPLO DE USO DA FUNÇÃO
cat("\nPara visualizar um gene específico, use: visualizar_gene('NomeDoGene')\n")
cat("Exemplo: visualizar_gene('", top_genes$SYMBOL[1], "')\n", sep = "")

cat("\n✅ Análise completa! Use os gráficos e tabelas para selecionar seus genes.\n")
cat("Arquivos salvos:\n")
cat("1. genes_overlap_stats_4_datasets.csv - Todas as estatísticas\n")
cat("2. genes_recomendados_selecao.csv - Genes filtrados por critérios\n")

#### Z SCORE PARTE NOVA: 
# ==============================================================================
# ANÁLISE DE Z-SCORE COM VST - 4 DATASETS
# ==============================================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(tibble)

# ==============================================================================
# 1. CARREGAR ARQUIVOS VST - 4 DATASETS
# ==============================================================================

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

# USO - 4 DATASETS
vst_gse1 <- carregar_vst_definitivo("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE1/GSE1Expressao_Transformada_VST.csv", "GSE1")
vst_gse2 <- carregar_vst_definitivo("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE2/GSE2Expressao_Transformada_VST.csv", "GSE2")
vst_gse3 <- carregar_vst_definitivo("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE3/GSE3Expressao_Transformada_VST.csv", "GSE3")
vst_gse4 <- carregar_vst_definitivo("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE5/GSE299500_Results/GSE299500_VST_Normalized_Expression.csv", "GSE4")

#Cortar amostras indesejadas do GSE4: finais 10 e 11:
vst_gse4 <- vst_gse4 %>% dplyr::select(-GSM9039910, -GSM9039911)


# Verificar a estrutura dos dados
cat("\n=== ESTRUTURA DOS ARQUIVOS VST ===\n")
cat("GSE1 - Dimensões:", dim(vst_gse1), "\n")
cat("GSE2 - Dimensões:", dim(vst_gse2), "\n")
cat("GSE3 - Dimensões:", dim(vst_gse3), "\n")
cat("GSE4 - Dimensões:", dim(vst_gse4), "\n")

# ==============================================================================
# 2. FUNÇÕES PARA CÁLCULO DE Z-SCORE
# ==============================================================================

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

# Para GSE2
z_gene_gse2 <- zscore_por_gene(vst_gse2)
z_amostra_gse2 <- zscore_por_amostra(vst_gse2)
cat("GSE2 - Z-score calculado\n")

# Para GSE3
z_gene_gse3 <- zscore_por_gene(vst_gse3)
z_amostra_gse3 <- zscore_por_amostra(vst_gse3)
cat("GSE3 - Z-score calculado\n")

# Para GSE4
z_gene_gse4 <- zscore_por_gene(vst_gse4)
z_amostra_gse4 <- zscore_por_amostra(vst_gse4)
cat("GSE4 - Z-score calculado\n")

# ==============================================================================
# 3. GENES SELECIONADOS (ajuste conforme sua análise)
# ==============================================================================

# Exemplo - substitua pelos genes que você identificou na análise exploratória
genes_selecionados <-  c("Serpina1d", "Slc22a13", "Nccrp1", "C8a","Kcng1","Car5a","Akr1c18")

# ==============================================================================
# 4. FUNÇÃO PARA CRIAR GRÁFICO INDIVIDUAL POR DATASET
# ==============================================================================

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

# GSE2: 6 amostras -> CKD, CKD, CKD, MSC, MSC, MSC  
grupos_gse2 <- c("CKD", "CKD", "CKD", "MSC", "MSC", "MSC")

# GSE3: 4 amostras -> DN, DN, MSC, MSC
grupos_gse3 <- c("DN", "DN", "MSC", "MSC")

# GSE4: [AJUSTE CONFORME SEUS DADOS] - EXEMPLO: Controle, Controle, MSC, MSC
grupos_gse4 <- c("uIRI", "uIRI", "MSC", "MSC")  # AJUSTE!

# ==============================================================================
# 6. CRIAR GRÁFICOS INDIVIDUAIS
# ==============================================================================

cat("\n=== CRIANDO GRÁFICOS INDIVIDUAIS ===\n")

grafico_gse1 <- criar_grafico_zscore_com_grupos(z_gene_gse1, "GSE1", grupos_gse1)
grafico_gse2 <- criar_grafico_zscore_com_grupos(z_gene_gse2, "GSE2", grupos_gse2)
grafico_gse3 <- criar_grafico_zscore_com_grupos(z_gene_gse3, "GSE3", grupos_gse3)
grafico_gse4 <- criar_grafico_zscore_com_grupos(z_gene_gse4, "GSE4", grupos_gse4)

# Mostrar gráficos
if (!is.null(grafico_gse1)) print(grafico_gse1)
if (!is.null(grafico_gse2)) print(grafico_gse2)
if (!is.null(grafico_gse3)) print(grafico_gse3)
if (!is.null(grafico_gse4)) print(grafico_gse4)

# ==============================================================================
# 7. FUNÇÃO PARA PREPARAR DADOS CONJUNTOS (4 DATASETS)
# ==============================================================================

preparar_dados_conjuntos <- function(z_gene_gse1, z_gene_gse2, z_gene_gse3, z_gene_gse4,
                                     grupos_gse1, grupos_gse2, grupos_gse3, grupos_gse4) {
  
  # Lista de datasets
  datasets <- list(
    list(data = z_gene_gse1, grupos = grupos_gse1, nome = "GSE1"),
    list(data = z_gene_gse2, grupos = grupos_gse2, nome = "GSE2"), 
    list(data = z_gene_gse3, grupos = grupos_gse3, nome = "GSE3"),
    list(data = z_gene_gse4, grupos = grupos_gse4, nome = "GSE4")
  )
  
  dados_conjuntos <- data.frame()
  
  for (dataset in datasets) {
    z_df <- dataset$data
    grupos <- dataset$grupos
    nome_dataset <- dataset$nome
    
    # Verificar genes presentes
    genes_presentes <- genes_selecionados[genes_selecionados %in% rownames(z_df)]
    
    if (length(genes_presentes) > 0) {
      # Preparar dados
      dados_dataset <- z_df[genes_presentes, , drop = FALSE] %>%
        as.data.frame() %>%
        rownames_to_column("Gene") %>%
        pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
        mutate(
          Gene = factor(Gene, levels = genes_selecionados),
          Dataset = nome_dataset
        )
      
      # Adicionar grupos originais
      mapa_grupos <- data.frame(
        Amostra = colnames(z_df),
        Grupo_Original = grupos
      )
      
      dados_dataset <- dados_dataset %>%
        left_join(mapa_grupos, by = "Amostra") %>%
        # Criar grupo unificado: MSC vs Doença Renal vs Outros
        mutate(
          Grupo_Unificado = case_when(
            Grupo_Original == "MSC" ~ "MSC",
            Grupo_Original %in% c("AKI", "CKD", "DN",'uIRI') ~ "Doença Renal",
            Grupo_Original == "Controle" ~ "Controle",
            TRUE ~ "Outro"
          )
        )
      
      dados_conjuntos <- bind_rows(dados_conjuntos, dados_dataset)
    }
  }
  
  return(dados_conjuntos)
}

# ==============================================================================
# 8. PREPARAR DADOS CONJUNTOS
# ==============================================================================

dados_conjuntos <- preparar_dados_conjuntos(
  z_gene_gse1, z_gene_gse2, z_gene_gse3, z_gene_gse4,
  grupos_gse1, grupos_gse2, grupos_gse3, grupos_gse4
)

cat("\n=== DADOS CONJUNTOS PREPARADOS ===\n")
cat("Total de observações:", nrow(dados_conjuntos), "\n")
cat("Genes presentes:", paste(unique(dados_conjuntos$Gene), collapse = ", "), "\n")
cat("Datasets:", paste(unique(dados_conjuntos$Dataset), collapse = ", "), "\n")
cat("Grupos unificados:", paste(unique(dados_conjuntos$Grupo_Unificado), collapse = ", "), "\n")

# ==============================================================================
# 9. CRIAR TABELA PARA EXPORTAÇÃO (4 DATASETS)
# ==============================================================================

preparar_dados_tabela <- function(z_gene_gse1, z_gene_gse2, z_gene_gse3, z_gene_gse4,
                                  grupos_gse1, grupos_gse2, grupos_gse3, grupos_gse4) {
  
  # Lista de datasets para iterar
  datasets <- list(
    list(data = z_gene_gse1, grupos = grupos_gse1, nome = "GSE1"),
    list(data = z_gene_gse2, grupos = grupos_gse2, nome = "GSE2"), 
    list(data = z_gene_gse3, grupos = grupos_gse3, nome = "GSE3"),
    list(data = z_gene_gse4, grupos = grupos_gse4, nome = "GSE4")
  )
  
  tabela_final <- data.frame()
  
  for (dataset in datasets) {
    z_df <- dataset$data
    grupos <- dataset$grupos
    nome_dataset <- dataset$nome
    
    # Verifica quais genes existem neste dataset
    genes_presentes <- genes_selecionados[genes_selecionados %in% rownames(z_df)]
    
    if (length(genes_presentes) > 0) {
      # Filtra e transforma para formato longo
      dados_dataset <- z_df[genes_presentes, , drop = FALSE] %>%
        as.data.frame() %>%
        tibble::rownames_to_column("Gene") %>%
        pivot_longer(-Gene, names_to = "Amostra", values_to = "Z_Score") %>%
        mutate(
          Dataset = nome_dataset
        )
      
      # Cria mapa de grupos
      mapa_grupos <- data.frame(
        Amostra = colnames(z_df),
        Grupo_Original = grupos
      )
      
      # Junta tudo
      dados_dataset <- dados_dataset %>%
        left_join(mapa_grupos, by = "Amostra") %>%
        mutate(
          Grupo_Unificado = case_when(
            Grupo_Original == "MSC" ~ "MSC",
            Grupo_Original %in% c("AKI", "CKD", "DN",) ~ "Doença Renal",
            Grupo_Original == "Controle" ~ "Controle",
            TRUE ~ "Outro"
          )
        ) %>%
        # Reordena colunas para ficar bonito no Excel
        dplyr::select(Dataset, Amostra, Grupo_Original, Grupo_Unificado, Gene, Z_Score)
      
      tabela_final <- bind_rows(tabela_final, dados_dataset)
    }
  }
  
  return(tabela_final)
}

# ==============================================================================
# 10. EXPORTAR TABELA Z-SCORE
# ==============================================================================

# Verifica se os objetos Z-score existem
if(exists("z_gene_gse1") & exists("z_gene_gse2") & 
   exists("z_gene_gse3") & exists("z_gene_gse4")) {
  
  # Gera a tabela
  tabela_export <- preparar_dados_tabela(
    z_gene_gse1, z_gene_gse2, z_gene_gse3, z_gene_gse4,
    grupos_gse1, grupos_gse2, grupos_gse3, grupos_gse4
  )
  
  # Mostra prévia no console
  cat("\n=== TABELA GERADA ===\n")
  print(head(tabela_export, 10))
  
  # Salva em CSV
  arquivo_saida <- "tabela_zscores_genes_selecionados_4datasets.csv"
  write.csv(tabela_export, file = arquivo_saida, row.names = FALSE)
  
  cat("\n✅ Arquivo salvo em:", getwd(), "/", arquivo_saida, "\n")
  
} else {
  cat("\n❌ Erro: Objetos Z-score não encontrados. Execute o cálculo primeiro.\n")
}

# ==============================================================================
# 11. GRÁFICOS CONJUNTOS - 4 DATASETS
# ==============================================================================

cat("\n=== CRIANDO GRÁFICOS CONJUNTOS ===\n")

# GRÁFICO 1: Scatterplot básico
scatterplot_basico <- ggplot(dados_conjuntos, 
                             aes(x = Gene, y = Zscore, color = Grupo_Unificado, shape = Grupo_Unificado)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7) +
  geom_jitter(width = 0.2, size = 2.5, alpha = 0.7) +
  
  scale_color_manual(
    values = c("MSC" = "red", "Doença Renal" = "blue", "Controle" = "green4", "Outro" = "gray50")
  ) +
  
  scale_shape_manual(
    values = c("MSC" = 17, "Doença Renal" = 16, "Controle" = 15, "Outro" = 18)
  ) +
  
  labs(
    title = "Z-score de Expressão - Todos os Datasets",
    subtitle = paste(length(unique(dados_conjuntos$Gene)), "genes |", 
                     length(unique(dados_conjuntos$Dataset)), "datasets"),
    y = "Z-score", 
    x = NULL,
    color = "Grupo",
    shape = "Grupo"
  ) +
  
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 11, face = "bold"),
    axis.text.y = element_text(size = 10),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray40")
  )

print(scatterplot_basico)

# GRÁFICO 2: Scatterplot com separação por grupo no eixo X
dados_scatter_separado <- dados_conjuntos %>%
  mutate(
    # Criar posições X separadas para cada grupo
    Gene_num = as.numeric(factor(Gene, levels = genes_selecionados)),
    Posicao_X = case_when(
      Grupo_Unificado == "Doença Renal" ~ Gene_num - 0.2,
      Grupo_Unificado == "MSC" ~ Gene_num,
      Grupo_Unificado == "Controle" ~ Gene_num + 0.2,
      TRUE ~ Gene_num + 0.3
    ),
    Gene_Posicao = factor(Gene, levels = genes_selecionados)
  )

scatterplot_separado <- ggplot(dados_scatter_separado, 
                               aes(x = Posicao_X, y = Zscore, 
                                   color = Grupo_Unificado, shape = Grupo_Unificado)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7) +
  geom_jitter(width = 0.05, height = 0, size = 2.5, alpha = 0.8) +
  
  # Linhas verticais para separar genes
  geom_vline(
    xintercept = 1:length(genes_selecionados) + 0.5,
    linetype = "dotted", 
    color = "gray80", 
    alpha = 0.7
  ) +
  
  scale_color_manual(
    values = c("MSC" = "red", "Doença Renal" = "blue", "Controle" = "green4", "Outro" = "gray50")
  ) +
  
  scale_shape_manual(
    values = c("MSC" = 17, "Doença Renal" = 16, "Controle" = 15, "Outro" = 18)
  ) +
  
  scale_x_continuous(
    breaks = 1:length(genes_selecionados),
    labels = genes_selecionados,
    name = NULL
  ) +
  
  labs(
    title = "Z-score por Gene - Comparação entre Grupos",
    subtitle = "Posições deslocadas para visualização",
    y = "Z-score",
    color = "Grupo",
    shape = "Grupo"
  ) +
  
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 11, face = "bold"),
    axis.text.y = element_text(size = 10),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    panel.grid.major.x = element_blank()
  )

print(scatterplot_separado)

# GRÁFICO 3: Boxplot por gene e grupo
boxplot_genes <- ggplot(dados_conjuntos, 
                        aes(x = Gene, y = Zscore, fill = Grupo_Unificado)) +
  
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2), 
              size = 1.5, alpha = 0.6) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.5) +
  
  scale_fill_manual(
    values = c("MSC" = "red", "Doença Renal" = "blue", "Controle" = "green4", "Outro" = "gray70")
  ) +
  
  labs(
    title = "Distribuição de Z-score por Gene e Grupo",
    x = "Gene",
    y = "Z-score",
    fill = "Grupo"
  ) +
  
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 11, face = "bold"),
    legend.position = "top",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14)
  )

print(boxplot_genes)

# GRÁFICO 4: Heatmap de Z-score médio por gene e dataset
dados_heatmap <- dados_conjuntos %>%
  group_by(Gene, Dataset, Grupo_Unificado) %>%
  summarise(Zscore_medio = mean(Zscore, na.rm = TRUE), .groups = 'drop') %>%
  pivot_wider(names_from = Dataset, values_from = Zscore_medio, values_fill = 0)

# Converter para matriz para heatmap
matriz_heatmap <- dados_heatmap %>%
  column_to_rownames("Gene") %>%
  select(-Grupo_Unificado) %>%
  as.matrix()

if(nrow(matriz_heatmap) > 1 & ncol(matriz_heatmap) > 1) {
  library(pheatmap)
  
  pheatmap(
    matriz_heatmap,
    main = "Z-score Médio por Gene e Dataset",
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    display_numbers = TRUE,
    number_format = "%.2f",
    fontsize = 12,
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    border_color = "gray80"
  )
}

# ==============================================================================
# 12. SALVAR GRÁFICOS
# ==============================================================================

# Salvar gráficos em arquivos
ggsave("scatterplot_zscores_4datasets.png", scatterplot_basico, width = 12, height = 8, dpi = 300)
ggsave("scatterplot_separado_4datasets.png", scatterplot_separado, width = 14, height = 8, dpi = 300)
ggsave("boxplot_zscores_4datasets.png", boxplot_genes, width = 14, height = 8, dpi = 300)

# Salvar gráficos individuais
if (!is.null(grafico_gse1)) ggsave("zscore_GSE1.png", grafico_gse1, width = 10, height = 7, dpi = 300)
if (!is.null(grafico_gse2)) ggsave("zscore_GSE2.png", grafico_gse2, width = 10, height = 7, dpi = 300)
if (!is.null(grafico_gse3)) ggsave("zscore_GSE3.png", grafico_gse3, width = 10, height = 7, dpi = 300)
if (!is.null(grafico_gse4)) ggsave("zscore_GSE4.png", grafico_gse4, width = 10, height = 7, dpi = 300)

cat("\n✅ ANÁLISE CONCLUÍDA!\n")
cat("📊 Gráficos salvos na pasta de trabalho\n")
cat("📁 Tabela exportada: tabela_zscores_genes_selecionados_4datasets.csv\n")






#### PARTE DO TCC ####################

library(ggplot2)
library(dplyr)
library(tidyr)

# Genes selecionados na ORDEM ESPECÍFICA
genes_ordenados <- c("Pak3", "Ccl12", "Tnn", "Gjd2")

# Função para garantir que todos os genes estejam presentes em cada dataset (com valor 0 para ausentes)
preparar_dados_completos <- function(dataset, nome_dataset, genes_alvo) {
  dados <- dataset %>%
    filter(SYMBOL %in% genes_alvo) %>%
    select(SYMBOL, log2FoldChange)
  
  # Verificar quais genes estão faltando
  genes_faltantes <- setdiff(genes_alvo, dados$SYMBOL)
  
  if (length(genes_faltantes) > 0) {
    cat("⚠️  No", nome_dataset, "faltam os genes:", paste(genes_faltantes, collapse = ", "), "→ definindo como 0\n")
    
    # Adicionar linhas com valor 0 para genes faltantes
    dados_faltantes <- data.frame(
      SYMBOL = genes_faltantes,
      log2FoldChange = 0
    )
    dados <- bind_rows(dados, dados_faltantes)
  }
  
  dados$Dataset <- nome_dataset
  return(dados)
}

# Preparar dados completos para cada dataset
dados_gse1 <- preparar_dados_completos(GSE11.25, "GSE1", genes_ordenados)
dados_gse2 <- preparar_dados_completos(GSE21.25, "GSE2", genes_ordenados)
dados_gse3 <- preparar_dados_completos(GSE31.25, "GSE3", genes_ordenados)

# Combinar todos os dados
dados_combinados <- bind_rows(dados_gse1, dados_gse2, dados_gse3) %>%
  # Definir a ordem dos fatores
  mutate(SYMBOL = factor(SYMBOL, levels = genes_ordenados))

# Verificar os dados
cat("=== DADOS COMBINADOS ===\n")
print(dados_combinados)

# Gráfico de linhas
ggplot(dados_combinados, aes(x = SYMBOL, y = log2FoldChange, color = Dataset, group = Dataset)) +
  geom_line(size = 1.2, alpha = 0.8) +
  geom_point(size = 3) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray", size = 0.8) +
  labs(
    title = "",
    subtitle = "",
    x = "Gene",
    y = "Log2 Fold Change",
    color = "Dataset"
  ) +
  scale_color_manual(values = c("GSE1" = "#E41A1C", "GSE2" = "#377EB8", "GSE3" = "#4DAF4A")) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 10),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
    legend.position = "top"
  )


library(ggplot2)
library(dplyr)
library(tidyr)

# Genes selecionados
genes_selecionados <- c("Pak3", "Ccl12", "Tnn", "Gjd2")

# Função para calcular médias por gene
calcular_medias_por_gene <- function() {
  
  # Combinar dados dos 3 datasets
  dados_combinados <- bind_rows(
    GSE11.25 %>% select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE1"),
    GSE21.25 %>% select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE2"), 
    GSE31.25 %>% select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE3")
  )
  
  # Calcular médias por gene
  medias_genes <- dados_combinados %>%
    group_by(SYMBOL) %>%
    summarise(
      n_datasets = n(),  # Número de datasets onde o gene aparece
      media_abs_log2fc = mean(abs(log2FoldChange), na.rm = TRUE),
      media_padj = mean(padj, na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    filter(!is.na(media_abs_log2fc) & !is.na(media_padj)) %>%
    mutate(
      Grupo = ifelse(SYMBOL %in% genes_selecionados, "Genes Selecionados", "Outros Genes")
    )
  
  return(medias_genes)
}

# Calcular médias
dados_medias <- calcular_medias_por_gene()

# Verificar os dados
cat("=== DADOS DAS MÉDIAS ===\n")
print(dados_medias %>% filter(Grupo == "Genes Selecionados"))

# Scatterplot
ggplot(dados_medias, aes(x = media_abs_log2fc, y = media_padj, color = Grupo)) +
  geom_point(alpha = 0.6, size = 2) +
  # Destacar genes selecionados
  geom_point(data = filter(dados_medias, Grupo == "Genes Selecionados"), 
             size = 4, alpha = 0.8) +
  # Adicionar labels para genes selecionados
  geom_text(data = filter(dados_medias, Grupo == "Genes Selecionados"),
            aes(label = SYMBOL), vjust = -0.8, hjust = 0.5, size = 4, fontface = "bold") +
  scale_color_manual(values = c("Genes Selecionados" = "blue", "Outros Genes" = "gray60")) +
  labs(
    title = "Relação entre Significância e Magnitude da Expressão Diferencial",
    subtitle = "Média |Log2FC| vs Média padj nos 3 Datasets",
    x = "Média do Valor Absoluto do Log2FC",
    y = "Média do padj",
    color = ""
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "top"
  )
##########################
library(ggplot2)
library(dplyr)
library(tidyr)

# Genes selecionados
genes_selecionados <- c("PAK3", "CCL12", "TNN", "GJD2")

# Função para calcular médias para genes em pelo menos 2 datasets
calcular_medias_genes_min2 <- function() {
  
  # Lista de datasets
  datasets <- list(GSE1 = GSE11.25, GSE2 = GSE21.25, GSE3 = GSE31.25)
  
  # Encontrar genes presentes em cada dataset
  genes_por_dataset <- list()
  for (nome in names(datasets)) {
    genes_por_dataset[[nome]] <- unique(datasets[[nome]]$SYMBOL)
  }
  
  # Função para encontrar genes em pelo menos n datasets
  encontrar_genes_min_n <- function(n) {
    all_genes <- unique(unlist(genes_por_dataset))
    genes_min_n <- c()
    
    for (gene in all_genes) {
      count <- sum(sapply(genes_por_dataset, function(x) gene %in% x))
      if (count >= n) {
        genes_min_n <- c(genes_min_n, gene)
      }
    }
    return(genes_min_n)
  }
  
  # Genes em pelo menos 2 datasets
  genes_min_2 <- encontrar_genes_min_n(2)
  
  cat("Genes em pelo menos 2 datasets:", length(genes_min_2), "\n")
  cat("Genes selecionados em ≥2 datasets:\n")
  genes_selecionados_validos <- genes_selecionados[genes_selecionados %in% genes_min_2]
  print(genes_selecionados_validos)
  
  # Combinar dados apenas dos genes válidos
  dados_combinados <- bind_rows(
    GSE11.25 %>% filter(SYMBOL %in% genes_min_2) %>% select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE1"),
    GSE21.25 %>% filter(SYMBOL %in% genes_min_2) %>% select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE2"), 
    GSE31.25 %>% filter(SYMBOL %in% genes_min_2) %>% select(SYMBOL, log2FoldChange, padj) %>% mutate(Dataset = "GSE3")
  )
  
  # Verificar se temos dados
  cat("Total de observações após filtro:", nrow(dados_combinados), "\n")
  
  # Calcular médias por gene
  medias_genes <- dados_combinados %>%
    group_by(SYMBOL) %>%
    summarise(
      n_datasets = n_distinct(Dataset),  # Número de datasets onde o gene aparece
      media_abs_log2fc = mean(abs(log2FoldChange), na.rm = TRUE),
      media_padj = mean(padj, na.rm = TRUE),
      .groups = 'drop'
    ) %>%
    filter(!is.na(media_abs_log2fc) & !is.na(media_padj)) %>%
    mutate(
      Grupo = ifelse(SYMBOL %in% genes_selecionados, "Genes Selecionados", "Outros Genes"),
      n_datasets_label = paste0(n_datasets, "/3")
    )
  
  return(medias_genes)
}

# Calcular médias para genes em ≥2 datasets
dados_medias <- calcular_medias_genes_min2()

# Verificar os dados
cat("=== DADOS DAS MÉDIAS (GENES EM ≥2 DATASETS) ===\n")
cat("Total de genes analisados:", nrow(dados_medias), "\n")
cat("Genes selecionados encontrados:\n")
print(dados_medias %>% filter(Grupo == "Genes Selecionados"))

# Scatterplot mostrando número de datasets
ggplot(dados_medias, aes(x = media_abs_log2fc, y = media_padj, color = Grupo)) +
  geom_point(alpha = 0.7, size = 3) +
  # Destacar genes selecionados
  geom_point(data = filter(dados_medias, Grupo == "Genes Selecionados"), 
             size = 5, alpha = 0.9) +
  # Adicionar labels para genes selecionados
  geom_text(data = filter(dados_medias, Grupo == "Genes Selecionados"),
            aes(label = SYMBOL), vjust = -0.8, hjust = 0.5, size = 4, fontface = "bold") +
  scale_color_manual(values = c("Genes Selecionados" = "blue", "Outros Genes" = "gray60")) +
  labs(
    title = "Relação entre Significância e Magnitude da Expressão Diferencial",
    subtitle = "Média |Log2FC| vs Média padj (genes em ≥2 datasets)",
    x = "Média do Valor Absoluto do Log2FC",
    y = "Média do padj",
    color = ""
  ) +
  theme_classic() +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "top"
  )
## Z SCORE COM VST 
library(dplyr)
library(ggplot2)
#
library(dplyr)
library(tidyverse)

# Solução definitiva - força conversão numérica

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
# USO:
vst_gse1 <- carregar_vst_definitivo("C:/Users/gtaul/Desktop/Dados Galaxy/GSE 1 - Mus Musculus - 59958/GSE1Expressao_Transformada_VST.csv", "GSE1")
vst_gse2 <- carregar_vst_definitivo("C:/Users/gtaul/Desktop/Dados Galaxy/GSE 2 - Rattus norvergicus - 275449/GSE2Expressao_Transformada_VST.csv", "GSE2")
vst_gse3 <- carregar_vst_definitivo("C:/Users/gtaul/Desktop/Dados Galaxy/GSE 3 - Rattus norvergicus - 153217/GSE3Expressao_Transformada_VST.csv", "GSE3")

# Se os arquivos tiverem coluna 'feature_id' em vez de rownames:
# vst_gse1 <- read.csv("caminho/para/GSE1_VST.csv") %>% column_to_rownames("feature_id")

# Verificar a estrutura dos dados
cat("=== ESTRUTURA DOS ARQUIVOS VST ===\n")
cat("GSE1 - Dimensões:", dim(vst_gse1), "\n")
cat("GSE2 - Dimensões:", dim(vst_gse2), "\n")
cat("GSE3 - Dimensões:", dim(vst_gse3), "\n")

# Funções Z-score adaptadas para dataframes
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

# Para GSE2
z_gene_gse2 <- zscore_por_gene(vst_gse2)
z_amostra_gse2 <- zscore_por_amostra(vst_gse2)
cat("GSE2 - Z-score calculado\n")

# Para GSE3
z_gene_gse3 <- zscore_por_gene(vst_gse3)
z_amostra_gse3 <- zscore_por_amostra(vst_gse3)
cat("GSE3 - Z-score calculado\n")

library(ggplot2)
library(dplyr)
library(tidyr)

# Genes selecionados
genes_selecionados <- c("Pak3", "Ccl12", "Tnn", "Gjd2")

# Função para criar gráfico com grupos definidos manualmente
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
  
  # Adicionar informação dos grupos baseada na ordem das amostras
  amostras_ordenadas <- colnames(zscore_df)
  cat("Amostras no dataset:", paste(amostras_ordenadas, collapse = ", "), "\n")
  cat("Grupos definidos:", paste(grupos_amostras, collapse = ", "), "\n")
  
  # Mapear amostras para grupos
  mapa_grupos <- data.frame(
    Amostra = amostras_ordenadas,
    Grupo = grupos_amostras
  )
  
  # Juntar com os dados
  dados_plot <- dados_plot %>%
    left_join(mapa_grupos, by = "Amostra")
  
  # Gráfico
  ggplot(dados_plot, aes(x = Gene, y = Zscore, color = Grupo, group = Amostra)) +
    geom_line(alpha = 0.6, size = 0.8) +
    geom_point(size = 2.5, alpha = 0.8) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray", size = 0.8) +
    labs(
      title = paste("Z-score -", dataset_nome),
      subtitle = "Grupos definidos manualmente pela ordem das amostras",
      x = "Gene",
      y = "Z-score",
      color = "Grupo"
    ) +
    scale_color_manual(values = c(
      "AKI" = "deepskyblue", "CKD" = "steelblue", "DN" = "blue",
      "MSC" = "violetred"
    )) +
    theme_classic() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10),
      axis.text.x = element_text(angle = 45, hjust = 1, size = 11, face = "bold"),
      legend.position = "top"
    )
}

# DEFINIR GRUPOS PARA CADA DATASET BASEADO NA ORDEM DAS AMOSTRAS

# GSE1: 4 amostras -> AKI, AKI, MSC, MSC
grupos_gse1 <- c("AKI", "AKI", "MSC", "MSC")

# GSE2: 6 amostras -> CKD, CKD, CKD, MSC, MSC, MSC  
grupos_gse2 <- c("CKD", "CKD", "CKD", "MSC", "MSC", "MSC")

# GSE3: 4 amostras -> DN, DN, MSC, MSC
grupos_gse3 <- c("DN", "DN", "MSC", "MSC")

# Criar gráficos
grafico_gse1 <- criar_grafico_zscore_com_grupos(z_gene_gse1, "GSE1", grupos_gse1)
grafico_gse2 <- criar_grafico_zscore_com_grupos(z_gene_gse2, "GSE2", grupos_gse2)
grafico_gse3 <- criar_grafico_zscore_com_grupos(z_gene_gse3, "GSE3", grupos_gse3)

# Mostrar gráficos
if (!is.null(grafico_gse1)) print(grafico_gse1)
if (!is.null(grafico_gse2)) print(grafico_gse2)
if (!is.null(grafico_gse3)) print(grafico_gse3)

#GRÁFICO CONJUNTO 
library(ggplot2)
library(dplyr)
library(tidyr)

# Função para preparar dados conjuntos
preparar_dados_conjuntos <- function(z_gene_gse1, z_gene_gse2, z_gene_gse3, 
                                     grupos_gse1, grupos_gse2, grupos_gse3) {
  
  # Genes selecionados
  genes_selecionados <- c("Pak3", "Ccl12", "Tnn", "Gjd2")
  
  # Lista de datasets
  datasets <- list(
    list(data = z_gene_gse1, grupos = grupos_gse1, nome = "GSE1"),
    list(data = z_gene_gse2, grupos = grupos_gse2, nome = "GSE2"), 
    list(data = z_gene_gse3, grupos = grupos_gse3, nome = "GSE3")
  )
  
  dados_conjuntos <- data.frame()
  
  for (dataset in datasets) {
    z_df <- dataset$data
    grupos <- dataset$grupos
    nome_dataset <- dataset$nome
    
    # Verificar genes presentes
    genes_presentes <- genes_selecionados[genes_selecionados %in% rownames(z_df)]
    
    if (length(genes_presentes) > 0) {
      # Preparar dados
      dados_dataset <- z_df[genes_presentes, , drop = FALSE] %>%
        as.data.frame() %>%
        rownames_to_column("Gene") %>%
        pivot_longer(-Gene, names_to = "Amostra", values_to = "Zscore") %>%
        mutate(
          Gene = factor(Gene, levels = genes_selecionados),
          Dataset = nome_dataset
        )
      
      # Adicionar grupos originais
      mapa_grupos <- data.frame(
        Amostra = colnames(z_df),
        Grupo_Original = grupos
      )
      
      dados_dataset <- dados_dataset %>%
        left_join(mapa_grupos, by = "Amostra") %>%
        # Criar grupo unificado: MSC vs Doença Renal
        mutate(
          Grupo_Unificado = case_when(
            Grupo_Original == "MSC" ~ "MSC",
            Grupo_Original %in% c("AKI", "CKD", "DN") ~ "Doença Renal",
            TRUE ~ "Outro"
          )
        )
      
      dados_conjuntos <- bind_rows(dados_conjuntos, dados_dataset)
    }
  }
  
  return(dados_conjuntos)
}

# Preparar dados conjuntos
dados_conjuntos <- preparar_dados_conjuntos(
  z_gene_gse1, z_gene_gse2, z_gene_gse3,
  grupos_gse1, grupos_gse2, grupos_gse3
)

cat("Dados conjuntos preparados:\n")
cat("Total de observações:", nrow(dados_conjuntos), "\n")
cat("Genes presentes:", paste(unique(dados_conjuntos$Gene), collapse = ", "), "\n")
cat("Datasets:", paste(unique(dados_conjuntos$Dataset), collapse = ", "), "\n")
cat("Grupos unificados:", paste(unique(dados_conjuntos$Grupo_Unificado), collapse = ", "), "\n")

################ EXTRAIR Z SCORES DADOS UNIFICADOS ###############
library(dplyr)
library(tidyr)
BiocManager::install('tibble')
library(tibble)

# ==============================================================================
# 1. FUNÇÃO PARA PREPARAR DADOS (Baseada no seu script original)
# ==============================================================================
preparar_dados_tabela <- function(z_gene_gse1, z_gene_gse2, z_gene_gse3, 
                                  grupos_gse1, grupos_gse2, grupos_gse3) {
  
  # Genes de interesse (Nota: Seus dados originais usam "Pak3", "Ccl12" (Capitalized).
  # Ajuste se necessário para "PAK3" (All Caps) dependendo de como está no VST carregado)
  genes_selecionados <- c("Pak3", "Ccl12", "Tnn", "Gjd2")
  
  # Lista de datasets para iterar
  datasets <- list(
    list(data = z_gene_gse1, grupos = grupos_gse1, nome = "GSE1"),
    list(data = z_gene_gse2, grupos = grupos_gse2, nome = "GSE2"), 
    list(data = z_gene_gse3, grupos = grupos_gse3, nome = "GSE3")
  )
  
  tabela_final <- data.frame()
  
  for (dataset in datasets) {
    z_df <- dataset$data
    grupos <- dataset$grupos
    nome_dataset <- dataset$nome
    
    # Verifica quais genes existem neste dataset
    genes_presentes <- genes_selecionados[genes_selecionados %in% rownames(z_df)]
    
    if (length(genes_presentes) > 0) {
      # Filtra e transforma para formato longo
      dados_dataset <- z_df[genes_presentes, , drop = FALSE] %>%
        as.data.frame() %>%
        tibble::rownames_to_column("Gene") %>%
        pivot_longer(-Gene, names_to = "Amostra", values_to = "Z_Score") %>%
        mutate(
          Dataset = nome_dataset
        )
      
      # Cria mapa de grupos
      mapa_grupos <- data.frame(
        Amostra = colnames(z_df),
        Grupo_Original = grupos
      )
      
      # Junta tudo
      dados_dataset <- dados_dataset %>%
        left_join(mapa_grupos, by = "Amostra") %>%
        mutate(
          Grupo_Unificado = case_when(
            Grupo_Original == "MSC" ~ "MSC",
            Grupo_Original %in% c("AKI", "CKD", "DN") ~ "Doença Renal",
            TRUE ~ "Outro"
          )
        ) %>%
        # Reordena colunas para ficar bonito no Excel
        select(Dataset, Amostra, Grupo_Original, Grupo_Unificado, Gene, Z_Score)
      
      tabela_final <- bind_rows(tabela_final, dados_dataset)
    }
  }
  
  return(tabela_final)
}

# ==============================================================================
# 2. EXECUÇÃO E EXPORTAÇÃO
# ==============================================================================

# Definição dos grupos (Conforme seu script original)
grupos_gse1 <- c("AKI", "AKI", "MSC", "MSC")
grupos_gse2 <- c("CKD", "CKD", "CKD", "MSC", "MSC", "MSC")
grupos_gse3 <- c("DN", "DN", "MSC", "MSC")

# Verifica se os objetos Z-score existem antes de rodar
if(exists("z_gene_gse1") & exists("z_gene_gse2") & exists("z_gene_gse3")) {
  
  # Gera a tabela
  tabela_export <- preparar_dados_tabela(
    z_gene_gse1, z_gene_gse2, z_gene_gse3,
    grupos_gse1, grupos_gse2, grupos_gse3
  )
  
  # Mostra prévia no console
  cat("Tabela gerada com sucesso!\n")
  print(head(tabela_export))
  
  # Salva em CSV
  arquivo_saida <- "tabela_zscores_genes_selecionados.csv"
  write.csv(tabela_export, file = arquivo_saida, row.names = FALSE)
  
  cat("\nArquivo salvo em:", getwd(), "/", arquivo_saida, "\n")
  
} else {
  cat("Erro: Os objetos 'z_gene_gse1', 'z_gene_gse2' e 'z_gene_gse3' não foram encontrados.\n")
  cat("Por favor, rode o script de cálculo de Z-score primeiro.\n")
}


#cRIAR GRÁFICO
# Gráfico conjunto mostrando todos os datasets
# Scatterplot adaptado do seu molde
scatterplot_adaptado <- ggplot(dados_conjuntos, 
                               aes(x = Gene, y = Zscore, color = Grupo_Unificado, shape = Grupo_Unificado)) +
  
  # Linha tracejada no zero (fica atrás dos pontos)
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  
  # Pontos com jitter para evitar sobreposição
  geom_jitter(width = 0.2, size = 2.5) +
  
  # Cores manuais - MSC (vermelho) e Doença Renal (azul)
  scale_color_manual(
    values = c("MSC" = "red", "Doença Renal" = "blue"),
    labels = c("MSC" = "MSC", "Doença Renal" = "Doença Renal")
  ) +
  
  # Formatos - MSC (triângulo) e Doença Renal (círculo)
  scale_shape_manual(
    values = c("MSC" = 17, "Doença Renal" = 16),  # 17 = triângulo, 16 = círculo
    labels = c("MSC" = "MSC", "Doença Renal" = "Doença Renal")
  ) +
  
  # Títulos
  labs(
    y = "Z-score de Expressão", 
    x = NULL,  # Remove título "Gene"
    color = "Grupo",
    shape = "Grupo"
  ) +
  
  # Tema classic (fundo branco)
  theme_classic() +
  
  # Ajustes de texto
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, color = "black", size = 10),
    axis.text.y = element_text(color = "black", size = 10),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

print(scatterplot_adaptado)

# Método mais eficaz: separar os grupos no eixo X
dados_scatter_separado <- dados_conjuntos %>%
  mutate(
    # Criar posições X separadas para cada grupo
    Posicao_X = case_when(
      Grupo_Unificado == "Doença Renal" ~ as.numeric(factor(Gene)) - 0.15,
      Grupo_Unificado == "MSC" ~ as.numeric(factor(Gene)) + 0.15
    ),
    Gene_Posicao = factor(Gene, levels = unique(Gene))
  )

scatterplot_separado_x <- ggplot(dados_scatter_separado, 
                                 aes(x = Posicao_X, y = Zscore, color = Grupo_Unificado, shape = Grupo_Unificado)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_jitter(width = 0.05, height = 0, size = 2.5, alpha = 0.8) +  # height = 0 para não espalhar verticalmente
  
  # Linhas verticais para separar visualmente os genes
  geom_vline(
    xintercept = 1:length(levels(dados_scatter_separado$Gene_Posicao)) + 0.5,
    linetype = "dotted", 
    color = "gray80", 
    alpha = 0.5
  ) +
  
  scale_color_manual(
    values = c("MSC" = "red", "Doença Renal" = "blue")
  ) +
  scale_shape_manual(
    values = c("MSC" = 17, "Doença Renal" = 16)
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
    legend.position = "right",
    panel.grid.major.x = element_blank()
  )

print(scatterplot_separado_x)

###########3
# Calcular TNN - GJD2 para cada amostra (será o eixo Y)
calcular_diferenca_y <- function(dados_conjuntos) {
  
  # Organizar dados em formato wide para calcular a diferença
  dados_wide <- dados_conjuntos %>%
    filter(Gene %in% c("Tnn", "Gjd2")) %>%
    select(Amostra, Gene, Zscore, Dataset, Grupo_Unificado) %>%
    pivot_wider(
      names_from = Gene,
      values_from = Zscore
    ) %>%
    # Calcular TNN - GJD2 (será o eixo Y)
    mutate(
      Diferenca_TNN_GJD2 = Tnn - Gjd2
    ) %>%
    # Manter apenas as colunas necessárias
    select(Amostra, Dataset, Grupo_Unificado, Diferenca_TNN_GJD2)
  
  return(dados_wide)
}

# Calcular as diferenças
dados_diferenca_y <- calcular_diferenca_y(dados_conjuntos)

# Verificar os dados
cat("Dados de TNN - GJD2 (eixo Y):\n")
print(head(dados_diferenca_y))

# Scatterplot com Y = TNN - GJD2 e grupos no eixo X
scatterplot_diferenca_y <- ggplot(dados_diferenca_y, 
                                  aes(x = Grupo_Unificado, y = Diferenca_TNN_GJD2, 
                                      color = Grupo_Unificado, shape = Grupo_Unificado)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  
  # Pontos com jitter horizontal
  geom_jitter(
    width = 0.2,
    height = 0,
    size = 3.5,
    alpha = 0.8
  ) +
  
  scale_color_manual(
    values = c("MSC" = "red", "Doença Renal" = "blue")
  ) +
  scale_shape_manual(
    values = c("MSC" = 17, "Doença Renal" = 16)
  ) +
  
  labs(
    y = "TNN - GJD2 (Z-score)",
    x = "Grupo",
    title = "Diferença de Expressão: TNN - GJD2",
    subtitle = "Valores positivos = TNN > GJD2 | Valores negativos = TNN < GJD2",
    color = "Grupo",
    shape = "Grupo"
  ) +
  
  theme_classic() +
  theme(
    axis.text = element_text(color = "black", size = 10),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11)
  )

print(scatterplot_diferenca_y)

# Extrair dados para CSV
dados_para_csv <- dados_diferenca_y %>%
  arrange(Grupo_Unificado, Amostra)

# Visualizar os dados
cat("Dados completos para exportação:\n")
print(dados_para_csv)

# Exportar para CSV
write.csv(dados_para_csv, "diferenca_TNN_GJD2.csv", row.names = FALSE, fileEncoding = "UTF-8")

# Verificar estatísticas descritivas por grupo
cat("\nEstatísticas descritivas por grupo:\n")
estatisticas <- dados_para_csv %>%
  group_by(Grupo_Unificado) %>%
  summarise(
    n = n(),
    Media = mean(Diferenca_TNN_GJD2, na.rm = TRUE),
    Mediana = median(Diferenca_TNN_GJD2, na.rm = TRUE),
    Desvio_Padrao = sd(Diferenca_TNN_GJD2, na.rm = TRUE),
    Minimo = min(Diferenca_TNN_GJD2, na.rm = TRUE),
    Maximo = max(Diferenca_TNN_GJD2, na.rm = TRUE)
  )

print(estatisticas)

# Exportar estatísticas também
write.csv(estatisticas, "estatisticas_diferenca_TNN_GJD2.csv", row.names = FALSE, fileEncoding = "UTF-8")

cat("\nArquivos exportados com sucesso!")
cat("\n- diferenca_TNN_GJD2.csv: dados completos de todas as amostras")
cat("\n- estatisticas_diferenca_TNN_GJD2.csv: estatísticas descritivas por grupo")


########## NOVO - DIFERENÇA LRRC66 X CES1d

# Calcular Lrrc66 - Ces1e para cada amostra (será o eixo Y)
calcular_diferenca_y <- function(dados_conjuntos) {
  
  # Organizar dados em formato wide para calcular a diferença
  dados_wide <- dados_conjuntos %>%
    filter(Gene %in% c("Lrrc66", "Ces1e")) %>%
    select(Amostra, Gene, Zscore, Dataset, Grupo_Unificado) %>%
    pivot_wider(
      names_from = Gene,
      values_from = Zscore
    ) %>%
    # Calcular Lrrc66 (será o eixo Y)
    mutate(
      Diferenca_LRRC66_CES13 = Lrrc66 - Ces1e
    ) %>%
    # Manter apenas as colunas necessárias
    select(Amostra, Dataset, Grupo_Unificado, Diferenca_LRRC66_CES13)
  
  return(dados_wide)
}

# Calcular as diferenças
dados_diferenca_y <- calcular_diferenca_y(dados_conjuntos)

# Verificar os dados
cat("Dados de  Lrrc66 - Ces1e  (eixo Y):\n")
print(head(dados_diferenca_y))

# Scatterplot com Y =  Lrrc66 - Ces1e  e grupos no eixo X
scatterplot_diferenca_y <- ggplot(dados_diferenca_y, 
                                  aes(x = Grupo_Unificado, y = Diferenca_LRRC66_CES13, 
                                      color = Grupo_Unificado, shape = Grupo_Unificado)) +
  
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  
  # Pontos com jitter horizontal
  geom_jitter(
    width = 0.2,
    height = 0,
    size = 3.5,
    alpha = 0.8
  ) +
  
  scale_color_manual(
    values = c("MSC" = "red", "Doença Renal" = "blue")
  ) +
  scale_shape_manual(
    values = c("MSC" = 17, "Doença Renal" = 16)
  ) +
  
  labs(
    y = " Lrrc66 - Ces1e  (Z-score)",
    x = "Grupo",
    title = "Diferença de Expressão:  Lrrc66 - Ces1e",
    subtitle = "Valores positivos =  Lrrc66 > Ces1e | Valores negativos = Lrrc66 < Ces1e",
    color = "Grupo",
    shape = "Grupo"
  ) +
  
  theme_classic() +
  theme(
    axis.text = element_text(color = "black", size = 10),
    legend.position = "right",
    plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
    plot.subtitle = element_text(hjust = 0.5, size = 11)
  )

print(scatterplot_diferenca_y)

# Extrair dados para CSV
dados_para_csv <- dados_diferenca_y %>%
  arrange(Grupo_Unificado, Amostra)

# Visualizar os dados
cat("Dados completos para exportação:\n")
print(dados_para_csv)

# Exportar para CSV
write.csv(dados_para_csv, "diferenca_TNN_GJD2.csv", row.names = FALSE, fileEncoding = "UTF-8")

# Verificar estatísticas descritivas por grupo
cat("\nEstatísticas descritivas por grupo:\n")
estatisticas <- dados_para_csv %>%
  group_by(Grupo_Unificado) %>%
  summarise(
    n = n(),
    Media = mean(Diferenca_TNN_GJD2, na.rm = TRUE),
    Mediana = median(Diferenca_TNN_GJD2, na.rm = TRUE),
    Desvio_Padrao = sd(Diferenca_TNN_GJD2, na.rm = TRUE),
    Minimo = min(Diferenca_TNN_GJD2, na.rm = TRUE),
    Maximo = max(Diferenca_TNN_GJD2, na.rm = TRUE)
  )

print(estatisticas)


# ==================== ANÁLISE DE DIFERENÇAS ENTRE GENES SELECIONADOS ====================
# ==================== DIFFERENCE ANALYSIS BETWEEN SELECTED GENES ====================

# Genes de interesse / Genes of interest
genes_analise <- c("Tnn", "Nccrp1", "Xlr3b", "Muc4")  # Ajuste os nomes conforme seu banco

# Verificar se todos os genes existem nos dados
genes_presentes <- genes_analise[genes_analise %in% unique(z_gene_long$Gene)]
genes_ausentes <- genes_analise[!genes_analise %in% unique(z_gene_long$Gene)]

cat("📊 Genes encontrados:", paste(genes_presentes, collapse = ", "), "\n")
if(length(genes_ausentes) > 0) {
  cat("⚠️ Genes NÃO encontrados:", paste(genes_ausentes, collapse = ", "), "\n")
}

# Se os genes não forem encontrados, use os nomes exatos do seu banco
# If genes are not found, use the exact names from your database
# (Descomente e ajuste se necessário)
# genes_analise <- c("Tnn", "Nccrp1", "Xlr3b", "Muc4")  # Ajuste conforme necessário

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
    select(Amostra, Gene, Zscore, Grupo) %>%
    pivot_wider(
      names_from = Gene,
      values_from = Zscore
    ) %>%
    # Calcular a diferença (gene1 - gene2)
    mutate(
      Diferenca = !!sym(gene1) - !!sym(gene2)
    ) %>%
    # Manter apenas as colunas necessárias
    select(Amostra, Grupo, Diferenca, !!sym(gene1), !!sym(gene2))
  
  return(dados_wide)
}

# ==================== CALCULAR AS 4 COMBINAÇÕES ====================
# ==================== CALCULATE THE 4 COMBINATIONS ====================

# Combinações: tnn vs xlr3b, tnn vs muc4, nccrp1 vs xlr3b, nccrp1 vs muc4
# Usando genes_presentes se disponível
if(length(genes_presentes) >= 4) {
  g1 <- genes_presentes[1]  # tnn
  g2 <- genes_presentes[2]  # nccrp1
  g3 <- genes_presentes[3]  # xlr3b
  g4 <- genes_presentes[4]  # muc4
} else {
  # Fallback para nomes originais (ajuste conforme necessário)
  g1 <- "Tnn"
  g2 <- "Nccrp1" 
  g3 <- "Xlr3b"
  g4 <- "Muc4"
}

# Calcular cada combinação
diff_1 <- calcular_diferenca_genes(z_gene_long, g1, g3)  # tnn - xlr3b
diff_2 <- calcular_diferenca_genes(z_gene_long, g1, g4)  # tnn - muc4
diff_3 <- calcular_diferenca_genes(z_gene_long, g2, g3)  # nccrp1 - xlr3b
diff_4 <- calcular_diferenca_genes(z_gene_long, g2, g4)  # nccrp1 - muc4

# Nomear as diferenças para facilitar
names(diff_1)[3] <- paste0("Diferenca_", g1, "_", g3)
names(diff_2)[3] <- paste0("Diferenca_", g1, "_", g4)
names(diff_3)[3] <- paste0("Diferenca_", g2, "_", g3)
names(diff_4)[3] <- paste0("Diferenca_", g2, "_", g4)

# ==================== FUNÇÃO PARA CRIAR SCATTERPLOT ====================
# ==================== FUNCTION TO CREATE SCATTERPLOT ====================

plot_diferenca <- function(dados, gene1, gene2, titulo) {
  
  if(is.null(dados) || nrow(dados) == 0) {
    return(NULL)
  }
  
  nome_diferenca <- paste0("Diferenca_", gene1, "_", gene2)
  
  ggplot(dados, aes(x = Grupo, y = !!sym(nome_diferenca), 
                    color = Grupo, shape = Grupo)) +
    
    geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7) +
    
    # Pontos com jitter horizontal
    geom_jitter(
      width = 0.15,
      height = 0,
      size = 4,
      alpha = 0.8
    ) +
    
    # Adicionar linha conectando os pontos? (opcional)
    # geom_line(aes(group = Amostra), alpha = 0.3, linetype = "dotted") +
    
    scale_color_manual(
      values = c(
        "AKI" = "deepskyblue",
        "MSC" = "violetred"
      ),
      labels = c("AKI" = "IRA", "MSC" = "IRA+CTM's")
    ) +
    
    scale_shape_manual(
      values = c(
        "AKI" = 16,
        "MSC" = 17
      ),
      labels = c("AKI" = "IRA", "MSC" = "IRA+CTM's")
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
      axis.text = element_text(color = "black", size = 11),
      axis.title = element_text(size = 11, face = "bold"),
      axis.text.x = element_text(size = 11),
      legend.position = "right",
      legend.title = element_text(face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray30")
    )
}

# ==================== CRIAR OS 4 GRÁFICOS ====================
# ==================== CREATE THE 4 PLOTS ====================

# Gráfico 1: tnn - xlr3b
p1 <- plot_diferenca(diff_1, g1, g3, 
                     paste0("Diferença de Expressão: ", g1, " - ", g3))

# Gráfico 2: tnn - muc4
p2 <- plot_diferenca(diff_2, g1, g4, 
                     paste0("Diferença de Expressão: ", g1, " - ", g4))

# Gráfico 3: nccrp1 - xlr3b
p3 <- plot_diferenca(diff_3, g2, g3, 
                     paste0("Diferença de Expressão: ", g2, " - ", g3))

# Gráfico 4: nccrp1 - muc4
p4 <- plot_diferenca(diff_4, g2, g4, 
                     paste0("Diferença de Expressão: ", g2, " - ", g4))

# ==================== EXIBIR GRÁFICOS INDIVIDUALMENTE ====================
# ==================== DISPLAY INDIVIDUAL PLOTS ====================

print(p1)
print(p2)
print(p3)
print(p4)

# ==================== SALVAR GRÁFICOS INDIVIDUALMENTE ====================
# ==================== SAVE INDIVIDUAL PLOTS ====================

if(!is.null(p1)) ggsave(paste0("Diferenca_", g1, "_", g3, ".png"), p1, width = 8, height = 6, dpi = 300)
if(!is.null(p2)) ggsave(paste0("Diferenca_", g1, "_", g4, ".png"), p2, width = 8, height = 6, dpi = 300)
if(!is.null(p3)) ggsave(paste0("Diferenca_", g2, "_", g3, ".png"), p3, width = 8, height = 6, dpi = 300)
if(!is.null(p4)) ggsave(paste0("Diferenca_", g2, "_", g4, ".png"), p4, width = 8, height = 6, dpi = 300)

# ==================== GRÁFICOS COMBINADOS ====================
# ==================== COMBINED PLOTS ====================
install.packages('patchwork')
library(patchwork)

# Combinar todos os 4 gráficos
graficos_combinados <- (p1 + p2) / (p3 + p4) +
  plot_annotation(
    title = "Diferenças de Expressão entre Genes",
    subtitle = "GSE59958 - AKI vs AKI+MSC",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      plot.subtitle = element_text(hjust = 0.5, size = 12)
    )
  )

print(graficos_combinados)
ggsave("Diferencas_Genes_Combinado.png", graficos_combinados, width = 14, height = 12, dpi = 300)

# ==================== TABELA RESUMO ====================
# ==================== SUMMARY TABLE ====================

# Combinar todos os dados de diferença em uma tabela
todos_diffs <- bind_rows(
  diff_1 %>% select(Amostra, Grupo, starts_with("Diferenca")),
  diff_2 %>% select(Amostra, Grupo, starts_with("Diferenca")),
  diff_3 %>% select(Amostra, Grupo, starts_with("Diferenca")),
  diff_4 %>% select(Amostra, Grupo, starts_with("Diferenca"))
)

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
    DP = sd(Diferenca, na.rm = TRUE),
    Minimo = min(Diferenca, na.rm = TRUE),
    Maximo = max(Diferenca, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n📊 RESUMO DAS DIFERENÇAS POR GRUPO:\n")
print(resumo_diffs)

# Salvar tabela
write.csv(resumo_diffs, "Resumo_Diferencas_Genes.csv", row.names = FALSE)

# ==================== TESTE ESTATÍSTICO ====================
# ==================== STATISTICAL TEST ====================

cat("\n📊 TESTES ESTATÍSTICOS (Wilcoxon/Mann-Whitney):\n")
for(nome_diff in names(diff_1)[3]) {
  # Extrair grupos
  aki_vals <- diff_1[[nome_diff]][diff_1$Grupo == "AKI"]
  msc_vals <- diff_1[[nome_diff]][diff_1$Grupo == "AKI+MSC"]
  
  if(length(aki_vals) > 0 && length(msc_vals) > 0) {
    teste <- wilcox.test(aki_vals, msc_vals)
    cat(paste0("\n", nome_diff, " - p-valor: ", format(teste$p.value, digits = 4), "\n"))
  }
}
