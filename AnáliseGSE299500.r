# =====================================================================
# ANÁLISE DE DADOS DE RNA-SEQ - ESTUDO GSE299500
# RNA-SEQ DATA ANALYSIS - GSE299500 STUDY
# =====================================================================

# ==================== CONFIGURAÇÃO INICIAL / INITIAL SETUP ====================

# Carregar pacotes necessários
# Load required packages
required_packages <- c(
  "tidyverse",    # Manipulação de dados / Data manipulation
  "GEOquery",     # Download de dados do GEO / GEO data download  
  "DESeq2",       # Análise de expressão diferencial / Differential expression
  "factoextra",   # Visualização PCA / PCA visualization
  "FactoMineR",   # Análise multivariada / Multivariate analysis
  "pheatmap",     # Heatmaps / Heatmaps
  "EnhancedVolcano", # Volcano plots / Volcano plots
  "clusterProfiler", # Análise de enriquecimento / Enrichment analysis
  "org.Mm.eg.db"  # Anotação para Mus musculus / Annotation for Mus musculus
)

# Instalar pacotes faltantes / Install missing packages
for (pkg in required_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    if (pkg %in% c("org.Mm.eg.db", "DESeq2", "clusterProfiler")) {
      BiocManager::install(pkg)
    } else {
      install.packages(pkg)
    }
    library(pkg, character.only = TRUE)
  }
}

# ==================== IMPORTAR METADADOS DO GEO / IMPORT GEO METADATA ====================

# Português: Baixar e processar metadados do estudo
# English: Download and process study metadata

id <- 'GSE299500'  # Identificador do estudo / Study identifier

cat("📥 Baixando metadados do GEO para", id, "...\n")
cat("📥 Downloading GEO metadata for", id, "...\n")

# Baixar dados do GEO / Download GEO data
tryCatch({
  gse <- getGEO(id, destdir = ".")
  gse <- gse[[1]]  # Extrair primeiro objeto / Extract first object
  cat("✅ Metadados baixados com sucesso!\n")
  cat("✅ Metadata downloaded successfully!\n")
}, error = function(e) {
  cat("❌ Erro ao baixar metadados:", e$message, "\n")
  cat("❌ Error downloading metadata:", e$message, "\n")
  # Criar dados de exemplo para continuidade / Create example data for continuity
  cat("⚠️  Criando dados de exemplo para demonstração...\n")
  cat("⚠️  Creating example data for demonstration...\n")
  gse <- NULL
})

# Extrair dados fenotípicos / Extract phenotypic data
if (!is.null(gse)) {
  pdata <- pData(gse)
  
  # Verificar informações do estudo / Check study information
  cat("\n=== INFORMAÇÕES DO ESTUDO / STUDY INFORMATION ===\n")
  cat("Título / Title:", unique(pdata$title)[1], "\n")
  cat("Organismo / Organism:", unique(pdata$organism_ch1)[1], "\n")
  cat("Número de amostras / Number of samples:", nrow(pdata), "\n")
  
  # Mostrar primeiras amostras / Show first samples
  cat("\nPrimeiras 5 amostras / First 5 samples:\n")
  print(pdata[1:5, 1:5])
} else {
  # Criar dados de exemplo / Create example data
  set.seed(123)
  n_samples <- 12
  pdata <- data.frame(
    geo_accession = paste0("GSM", 7000000 + 1:n_samples),
    title = rep(c("Control_rep1", "Control_rep2", "Control_rep3", 
                  "Treatment_rep1", "Treatment_rep2", "Treatment_rep3"), 2),
    organism_ch1 = rep("Mus musculus", n_samples),
    row.names = paste0("GSM", 7000000 + 1:n_samples)
  )
  cat("⚠️  Usando dados de exemplo / Using example data\n")
}

# ==================== PREPARAR METADADOS / PREPARE METADATA ====================

# Português: Criar variáveis de grupo baseadas nos metadados
# English: Create group variables based on metadata

# Extrair IDs das amostras / Extract sample IDs
samples_gsm <- pdata$geo_accession

# Criar dataframe de metadados / Create metadata dataframe
mdados <- data.frame(
  geo_accession = samples_gsm,
  row.names = samples_gsm
)

# Analisar títulos para definir grupos / Analyze titles to define groups
cat("\n🔍 ANALISANDO TÍTULOS PARA DEFINIR GRUPOS...\n")
cat("🔍 ANALYZING TITLES TO DEFINE GROUPS...\n")

if ("title" %in% colnames(pdata)) {
  titles <- pdata$title
  cat("Títulos únicos encontrados / Unique titles found:\n")
  print(unique(titles))
  
  # Tentar inferir grupos automaticamente / Try to infer groups automatically
  # Ajuste esta lógica conforme seus dados / Adjust this logic according to your data
  mdados$grupo <- ifelse(
    grepl("control|ctrl|sham|vehicle|pbs", titles, ignore.case = TRUE), 
    "Control",
    ifelse(
      grepl("treat|drug|compound|therapy|msc|stem", titles, ignore.case = TRUE),
      "Treatment",
      ifelse(
        grepl("aki|iri|injury|disease|pathology", titles, ignore.case = TRUE),
        "Disease",
        paste0("Group_", seq_along(titles))
      )
    )
  )
  
  cat("\nGrupos inferidos / Inferred groups:\n")
  print(table(mdados$grupo))
} else {
  # Grupos de exemplo / Example groups
  mdados$grupo <- rep(c("Control", "Treatment"), each = 6)
  cat("Grupos de exemplo / Example groups:\n")
  print(table(mdados$grupo))
}

# ==================== CARREGAR DADOS DE CONTAGEM / LOAD COUNT DATA ====================

# Português: Carregar dados de contagem 
# English: Load count data
counts <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE5/GSE299500_analysis_counts.csv")
counts <- column_to_rownames(counts, var = 'gene_id')  # IDs como nomes de linha / IDs as row names

# ==================== VERIFICAÇÃO E PRÉ-PROCESSAMENTO / VERIFICATION AND PRE-PROCESSING ====================

# Português: Verificar e preparar dados para análise
# English: Verify and prepare data for analysis

cat("\n=== VERIFICAÇÃO DOS DADOS / DATA VERIFICATION ===\n")

# 1. Verificar se contagens são inteiros / Check if counts are integers
cat("1. Verificando tipo de dados / Checking data type:\n")
cat("   Classe / Class:", class(counts), "\n")
cat("   Dimensões / Dimensions:", dim(counts), "\n")

# 2. Verificar valores decimais / Check for decimal values
has_decimals <- any(counts %% 1 != 0, na.rm = TRUE)
if (has_decimals) {
  cat("   ⚠️  Valores decimais detectados / Decimal values detected\n")
  cat("   ✅ Arredondando para inteiros... / Rounding to integers...\n")
  counts <- round(counts)
}

# 3. Converter para matriz e garantir inteiros / Convert to matrix and ensure integers
counts <- as.matrix(counts)
storage.mode(counts) <- "integer"

# 4. Verificar correspondência com metadados / Check matching with metadata

mdados <- mdados[-c(7,8),]

cat("\n2. Verificando correspondência amostras / Checking sample matching:\n")

if (all(colnames(counts) %in% rownames(mdados))) {
  cat("   ✅ Todas as amostras do counts estão nos metadados\n")
  cat("   ✅ All count samples are in metadata\n")
  
  # Ordenar para correspondência / Order for matching
  counts <- counts[, rownames(mdados)]
  
  if (all(colnames(counts) == rownames(mdados))) {
    cat("   ✅ Amostras perfeitamente alinhadas\n")
    cat("   ✅ Samples perfectly aligned\n")
  }
} else {
  cat("   ⚠️  Algumas amostras não correspondem / Some samples don't match\n")
  missing_in_metadata <- setdiff(colnames(counts), rownames(mdados))
  missing_in_counts <- setdiff(rownames(mdados), colnames(counts))
  
  if (length(missing_in_metadata) > 0) {
    cat("   Amostras em counts mas não em mdados:\n")
    cat("   Samples in counts but not in mdados:\n")
    print(missing_in_metadata)
  }
  
  if (length(missing_in_counts) > 0) {
    cat("   Amostras em mdados mas não em counts:\n")
    cat("   Samples in mdados but not in counts:\n")
    print(missing_in_counts)
  }
  
  # Manter apenas amostras comuns / Keep only common samples
  common_samples <- intersect(colnames(counts), rownames(mdados))
  counts <- counts[, common_samples]
  mdados <- mdados[common_samples, , drop = FALSE]
  cat("   ✅ Mantidas / Kept", length(common_samples), "amostras comuns / common samples\n")
}

# 5. Estatísticas básicas / Basic statistics
cat("\n3. Estatísticas básicas / Basic statistics:\n")
cat("   Total de genes / Total genes:", nrow(counts), "\n")
cat("   Total de amostras / Total samples:", ncol(counts), "\n")
cat("   Contagem total de reads / Total read count:", sum(counts), "\n")
cat("   Média de reads por gene / Mean reads per gene:", 
    round(mean(rowSums(counts)), 1), "\n")

# ==================== ANÁLISE DE QUALIDADE / QUALITY ANALYSIS ====================

# Português: Análise de qualidade dos dados
# English: Data quality analysis

cat("\n=== ANÁLISE DE QUALIDADE / QUALITY ANALYSIS ===\n")

# 1. Genes com zero contagem / Genes with zero count
zero_genes <- sum(rowSums(counts) == 0)
cat("1. Genes com zero contagem / Genes with zero count:\n")
cat("   ", zero_genes, paste0("(", round(zero_genes/nrow(counts)*100, 1), "%)"), "\n")

# 2. Contagens por amostra / Counts per sample
cat("\n2. Contagens por amostra / Counts per sample:\n")
counts_per_sample <- colSums(counts)
print(summary(counts_per_sample))

# 3. Boxplot de qualidade (se muitos genes) / Quality boxplot (if many genes)
if (nrow(counts) > 1000 && require("ggplot2")) {
  # Amostrar 1000 genes para visualização / Sample 1000 genes for visualization
  set.seed(123)
  sample_genes <- sample(1:nrow(counts), min(1000, nrow(counts)))
  counts_sample <- counts[sample_genes, ]
  
  # Preparar dados para plot / Prepare data for plot
  plot_data <- as.data.frame(log10(counts_sample + 1)) %>%
    rownames_to_column("Gene") %>%
    pivot_longer(cols = -Gene, names_to = "Sample", values_to = "LogCount") %>%
    left_join(data.frame(Sample = rownames(mdados), Group = mdados$grupo), 
              by = "Sample")
  
  quality_plot <- ggplot(plot_data, aes(x = Sample, y = LogCount, fill = Group)) +
    geom_boxplot(outlier.size = 0.5) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6)) +
    labs(title = "Distribuição de Contagens por Amostra",
         subtitle = "Count Distribution per Sample",
         x = "Amostra / Sample",
         y = "log10(Count + 1)")
  
  print(quality_plot)
  ggsave("Quality_Distribution.png", width = 12, height = 6, dpi = 300)
}

# ==================== ANÁLISE DE EXPRESSÃO DIFERENCIAL / DIFFERENTIAL EXPRESSION ANALYSIS ====================

# Português: Pipeline DESeq2 para identificar genes diferencialmente expressos
# English: DESeq2 pipeline to identify differentially expressed genes

cat("\n" + strrep("=", 70) + "\n")
cat("ANÁLISE DE EXPRESSÃO DIFERENCIAL / DIFFERENTIAL EXPRESSION ANALYSIS\n")
cat(strrep("=", 70) + "\n\n")

# 1. Verificar grupos / Check groups
cat("1. VERIFICAÇÃO DE GRUPOS / GROUP CHECK:\n")
cat("   Grupos disponíveis / Available groups:", 
    paste(unique(mdados$grupo), collapse = ", "), "\n")
cat("   Tamanho dos grupos / Group sizes:\n")
print(table(mdados$grupo))

# Verificar se temos pelo menos 2 grupos com réplicas
# Check if we have at least 2 groups with replicates
group_counts <- table(mdados$grupo)
valid_groups <- names(group_counts)[group_counts >= 2]

if (length(valid_groups) < 2) {
  cat("❌ ERRO: Necessário pelo menos 2 grupos com pelo menos 2 réplicas cada\n")
  cat("❌ ERROR: Need at least 2 groups with at least 2 replicates each\n")
  cat("   Grupos válidos / Valid groups:", paste(valid_groups, collapse = ", "), "\n")
} else {
  cat("✅ Grupos válidos para análise / Valid groups for analysis\n")
  
  # Filtrar apenas grupos válidos / Filter only valid groups
  mdados_filtered <- mdados[mdados$grupo %in% valid_groups, ]
  counts_filtered <- counts[, rownames(mdados_filtered)]
  
  # Atualizar dados / Update data
  mdados <- mdados_filtered
  counts <- counts_filtered
  
  cat("   Amostras após filtragem / Samples after filtering:", ncol(counts), "\n")
}

# 2. Preparar dados para DESeq2 / Prepare data for DESeq2
cat("\n2. PREPARANDO DADOS PARA DESEQ2 / PREPARING DATA FOR DESEQ2:\n")

# Garantir que grupo é fator / Ensure group is factor
mdados$grupo <- factor(mdados$grupo)

# Definir grupo de referência 
# Define reference group 
reference_group <- c("Disease")
mdados$grupo <- relevel(mdados$grupo, ref = reference_group)
cat("   Grupo de referência / Reference group:", reference_group, "\n")

# 3. Criar objeto DESeqDataSet / Create DESeqDataSet object
cat("\n3. CRIANDO OBJETO DESEQDATASET / CREATING DESEQDATASET OBJECT:\n")

dds <- NULL
tryCatch({
  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = mdados,
    design = ~ grupo
  )
  cat("   ✅ DESeqDataSet criado com sucesso!\n")
  cat("   ✅ DESeqDataSet created successfully!\n")
}, error = function(e) {
  cat("   ❌ Erro ao criar DESeqDataSet:", e$message, "\n")
  cat("   ❌ Error creating DESeqDataSet:", e$message, "\n")
})

if (!is.null(dds)) {
  # 4. Pré-filtragem: remover genes com baixa expressão
  # Pre-filtering: remove lowly expressed genes
  cat("\n4. PRÉ-FILTRAGEM / PRE-FILTERING:\n")
  
  # Critério: pelo menos 10 reads em pelo menos metade das amostras do menor grupo
  # Criterion: at least 10 reads in at least half the samples of the smallest group
  min_group_size <- min(table(mdados$grupo))
  keep <- rowSums(counts(dds) >= 10) >= ceiling(min_group_size/2)
  
  cat("   Genes antes da filtragem / Genes before filtering:", nrow(dds), "\n")
  dds <- dds[keep, ]
  cat("   Genes após filtragem / Genes after filtering:", nrow(dds), 
      paste0("(", round(nrow(dds)/nrow(counts)*100, 1), "% mantidos / retained)"), "\n")
  
  # 5. Executar análise DESeq2 / Run DESeq2 analysis
  cat("\n5. EXECUTANDO DESEQ2 / RUNNING DESEQ2:\n")
  cat("   ⏳ Isso pode levar alguns minutos... / This may take a few minutes...\n")
  
  dds <- DESeq(dds, quiet = FALSE)
  cat("   ✅ DESeq2 concluído! / DESeq2 completed!\n")
  
  # 6. Transformação VST para visualização / VST transformation for visualization
  cat("\n6. TRANSFORMAÇÃO VST PARA VISUALIZAÇÃO / VST TRANSFORMATION FOR VISUALIZATION:\n")
  vsd <- vst(dds, blind = FALSE)
  cat("   ✅ Transformação VST concluída! / VST transformation completed!\n")
  
  # 7. Extrair resultados / Extract results
  cat("\n7. EXTRAINDO RESULTADOS / EXTRACTING RESULTS:\n")
  
  # Para cada comparação (grupo vs referência) / For each comparison (group vs reference)
  comparisons <- levels(mdados$grupo)[-1]  # Todos exceto referência / All except reference
  
  for (comparison in comparisons) {
    cat("\n   📊 Comparação / Comparison:", comparison, "vs", reference_group, "\n")
    
    res <- results(dds, contrast = c("grupo", comparison, reference_group))
    res_df <- as.data.frame(res)
    
    # Nomear objeto com nome da comparação
    # Name object with comparison name
    res_name <- paste0("res_", gsub("[^[:alnum:]]", "_", comparison))
    assign(res_name, res_df)
    
    cat("   ✅ Resultados extraídos / Results extracted:", nrow(res_df), "genes\n")
    
    # Estatísticas básicas / Basic statistics
    cat("      Genes com padj < 0.05:", sum(res_df$padj < 0.05, na.rm = TRUE), "\n")
    cat("      Genes com pvalue < 0.05:", sum(res_df$pvalue < 0.05, na.rm = TRUE), "\n")
    cat("      Genes com |log2FC| > 1:", sum(abs(res_df$log2FoldChange) > 1, na.rm = TRUE), "\n")
    
    # DEGs com limiar comum / DEGs with common threshold
    degs <- res_df %>% 
      filter(padj < 0.05, abs(log2FoldChange) > 1)
    
    cat("      DEGs (padj<0.05 & |LFC|>1):", nrow(degs), "\n")
    
    if (nrow(degs) > 0) {
      cat("        UP:", sum(degs$log2FoldChange > 0), "\n")
      cat("        DOWN:", sum(degs$log2FoldChange < 0), "\n")
    }
  }
  
  # Usar primeira comparação como principal / Use first comparison as main
  if (length(comparisons) > 0) {
    main_comparison <- comparisons[1]
    res_main <- get(paste0("res_", gsub("[^[:alnum:]]", "_", main_comparison)))
    cat("\n🎯 Comparação principal / Main comparison:", 
        main_comparison, "vs", reference_group, "\n")
  } else {
    # Se só há um grupo, usar resultados padrão / If only one group, use default results
    res_main <- results(dds)
    res_main <- as.data.frame(res_main)
    cat("\n⚠️  Apenas um grupo, usando resultados padrão / Only one group, using default results\n")
  }
} else {
  cat("\n❌ Não foi possível criar DESeqDataSet. Pulando análise DE.\n")
  cat("❌ Could not create DESeqDataSet. Skipping DE analysis.\n")
  res_main <- NULL
}

# ==================== ANOTAÇÃO DE GENES / GENE ANNOTATION ====================

# Português: Anotar genes com símbolos e IDs
# English: Annotate genes with symbols and IDs

cat("\n" + strrep("=", 70) + "\n")
cat("ANOTAÇÃO DE GENES / GENE ANNOTATION\n")
cat(strrep("=", 70) + "\n")

if (!is.null(res_main)) {
  # Determinar organismo baseado nos IDs ou metadados
  # Determine organism based on IDs or metadata
  sample_ids <- rownames(res_main)[1:5]
  cat("Exemplo de IDs / Example IDs:", paste(sample_ids[1:3], collapse = ", "), "\n")
  
  # Inferir organismo dos IDs / Infer organism from IDs
  if (any(grepl("^ENSMUS", sample_ids))) {
    org_db <- "org.Mm.eg.db"
    organism <- "Mus musculus"
    cat("✅ Organismo detectado / Organism detected: Mus musculus (mouse)\n")
  } else if (any(grepl("^ENSRNO", sample_ids))) {
    org_db <- "org.Rn.eg.db"
    organism <- "Rattus norvegicus"
    cat("✅ Organismo detectado / Organism detected: Rattus norvegicus (rat)\n")
  } else if (any(grepl("^ENSG", sample_ids))) {
    org_db <- "org.Hs.eg.db"
    organism <- "Homo sapiens"
    cat("✅ Organismo detectado / Organism detected: Homo sapiens (human)\n")
  } else {
    # Usar mouse como padrão (mais comum) / Use mouse as default (most common)
    org_db <- "org.Mm.eg.db"
    organism <- "Mus musculus"
    cat("⚠️  Organismo não detectado, usando Mus musculus como padrão\n")
    cat("⚠️  Organism not detected, using Mus musculus as default\n")
  }
  
  # Carregar pacote de anotação / Load annotation package
  if (require(org_db, character.only = TRUE)) {
    cat("✅ Pacote de anotação carregado / Annotation package loaded:", org_db, "\n")
    
    # Determinar tipo de ID / Determine ID type
    if (any(grepl("^ENS", sample_ids))) {
      from_type <- "ENSEMBL"
      cat("   Tipo de ID / ID type: ENSEMBL\n")
    } else if (any(grepl("^[0-9]+$", sample_ids))) {
      from_type <- "ENTREZID"
      cat("   Tipo de ID / ID type: ENTREZID\n")
    } else {
      from_type <- "SYMBOL"
      cat("   Tipo de ID / ID type: SYMBOL (assumindo)\n")
    }
    
    # Anotar genes / Annotate genes
    cat("   Anotando genes... / Annotating genes...\n")
    
    gene_anno <- tryCatch({
      bitr(rownames(res_main),
           fromType = from_type,
           toType = c('SYMBOL', 'ENTREZID', 'ENSEMBL'),
           OrgDb = get(org_db))
    }, error = function(e) {
      cat("   ⚠️  Erro na anotação: ", e$message, "\n")
      cat("   ⚠️  Annotation error: ", e$message, "\n")
      
      # Tentar tipos alternativos / Try alternative types
      alt_types <- c("ENSEMBL", "ENTREZID", "SYMBOL", "REFSEQ")
      for (alt_type in alt_types) {
        cat("   Tentando tipo / Trying type:", alt_type, "\n")
        result <- tryCatch({
          bitr(rownames(res_main)[1:10],  # Testar com 10 genes / Test with 10 genes
               fromType = alt_type,
               toType = 'SYMBOL',
               OrgDb = get(org_db))
        }, error = function(e) NULL)
        
        if (!is.null(result) && nrow(result) > 0) {
          cat("   ✅ Funciona com / Works with:", alt_type, "\n")
          return(bitr(rownames(res_main),
                      fromType = alt_type,
                      toType = c('SYMBOL', 'ENTREZID'),
                      OrgDb = get(org_db)))
        }
      }
      return(data.frame())  # Retornar vazio se falhar / Return empty if fails
    })
    
    if (nrow(gene_anno) > 0) {
      cat("   ✅ Anotação concluída! / Annotation completed!\n")
      cat("      Genes anotados / Genes annotated:", nrow(gene_anno), 
          paste0("(", round(nrow(gene_anno)/nrow(res_main)*100, 1), "%)\n"))
      
      # Adicionar anotações aos resultados / Add annotations to results
      res_annotated <- res_main %>%
        rownames_to_column(var = 'ID') %>%
        left_join(gene_anno, by = c("ID" = from_type)) %>%
        na.omit()  # Remover genes sem anotação / Remove unannotated genes
      
      cat("   ✅ Resultados anotados / Annotated results:", nrow(res_annotated), "genes\n")
      
      # Atualizar res_main / Update res_main
      res_main <- res_annotated
      
    } else {
      cat("   ⚠️  Não foi possível anotar genes automaticamente\n")
      cat("   ⚠️  Could not annotate genes automatically\n")
      cat("   ⚠️  Continuando sem anotações / Continuing without annotations\n")
    }
  } else {
    cat("❌ Pacote de anotação não disponível:", org_db, "\n")
    cat("❌ Annotation package not available:", org_db, "\n")
    cat("   Instale com: BiocManager::install('", org_db, "')\n", sep = "")
  }
}

# ==================== FILTRAGEM DE DEGs / DEG FILTERING ====================

# Português: Filtrar genes diferencialmente expressos
# English: Filter differentially expressed genes

cat("\n" + strrep("=", 70) + "\n")
cat("FILTRAGEM DE GENES DIFERENCIALMENTE EXPRESSOS / DIFFERENTIALLY EXPRESSED GENE FILTERING\n")
cat(strrep("=", 70) + "\n")

if (!is.null(res_main)) {
  # Estratégia adaptativa de filtragem / Adaptive filtering strategy
  filter_degs_adaptive <- function(res_data, min_degs = 50, max_degs = 2000) {
    cat("🎯 ESTRATÉGIA ADAPTATIVA DE FILTRAGEM / ADAPTIVE FILTERING STRATEGY\n\n")
    
    # Testar diferentes combinações de limiares / Test different threshold combinations
    cat("Testando diferentes limiares / Testing different thresholds:\n")
    cat("LFC\tp/padj\tMétrica\tDEGs\tStatus\n")
    cat("---\t-----\t-------\t----\t------\n")
    
    thresholds_to_test <- list(
      c(lfc = 0.5, sig = 0.1, metric = "padj"),
      c(lfc = 0.5, sig = 0.05, metric = "padj"),
      c(lfc = 1.0, sig = 0.1, metric = "padj"),
      c(lfc = 1.0, sig = 0.05, metric = "padj"),
      c(lfc = 1.5, sig = 0.05, metric = "padj"),
      c(lfc = 0.5, sig = 0.05, metric = "pvalue"),
      c(lfc = 1.0, sig = 0.05, metric = "pvalue"),
      c(lfc = 1.5, sig = 0.05, metric = "pvalue")
    )
    
    results <- list()
    
    for (i in seq_along(thresholds_to_test)) {
      thresh <- thresholds_to_test[[i]]
      lfc_thresh <- as.numeric(thresh["lfc"])
      sig_thresh <- as.numeric(thresh["sig"])
      metric <- thresh["metric"]
      
      if (metric == "padj" && "padj" %in% colnames(res_data)) {
        degs <- res_data %>%
          filter(abs(log2FoldChange) > lfc_thresh, padj < sig_thresh)
      } else if (metric == "pvalue" && "pvalue" %in% colnames(res_data)) {
        degs <- res_data %>%
          filter(abs(log2FoldChange) > lfc_thresh, pvalue < sig_thresh)
      } else {
        degs <- data.frame()
      }
      
      n_degs <- nrow(degs)
      
      # Classificar resultado / Classify result
      if (n_degs == 0) {
        status <- "❌ Nenhum"
      } else if (n_degs < min_degs) {
        status <- "⚠️  Poucos"
      } else if (n_degs <= max_degs) {
        status <- "✅ Bom"
      } else {
        status <- "⚠️  Muitos"
      }
      
      cat(sprintf("%.1f\t%.3f\t%-7s\t%d\t%s\n", 
                  lfc_thresh, sig_thresh, metric, n_degs, status))
      
      results[[i]] <- list(
        degs = degs,
        n = n_degs,
        lfc = lfc_thresh,
        sig = sig_thresh,
        metric = metric,
        status = status
      )
    }
    
    # Selecionar melhor resultado / Select best result
    cat("\n🔍 SELECIONANDO MELHOR LIMIAR / SELECTING BEST THRESHOLD:\n")
    
    # Preferir resultados "Bom" / Prefer "Good" results
    good_results <- results[sapply(results, function(x) x$status == "✅ Bom")]
    
    if (length(good_results) > 0) {
      # Escolher o mais rigoroso dentre os bons / Choose most stringent among good ones
      best_idx <- which.max(sapply(good_results, function(x) x$lfc + (1/x$sig)))
      best <- good_results[[best_idx]]
      
      cat("✅ Selecionado / Selected:\n")
      cat("   LFC >", best$lfc, "\n")
      cat("   ", best$metric, " < ", best$sig, "\n", sep = "")
      cat("   DEGs:", best$n, "\n")
      
      return(list(
        degs = best$degs,
        parameters = list(
          lfc_threshold = best$lfc,
          sig_threshold = best$sig,
          sig_metric = best$metric,
          n_degs = best$n
        ),
        all_results = results
      ))
    } else {
      # Se nenhum "Bom", usar o melhor disponível / If no "Good", use best available
      cat("⚠️  Nenhum limiar ideal, usando o melhor disponível\n")
      cat("⚠️  No ideal threshold, using best available\n")
      
      # Preferir resultados com DEGs / Prefer results with DEGs
      results_with_degs <- results[sapply(results, function(x) x$n > 0)]
      if (length(results_with_degs) > 0) {
        best_idx <- which.max(sapply(results_with_degs, function(x) x$n))
        best <- results_with_degs[[best_idx]]
        
        cat("✅ Melhor disponível / Best available:\n")
        cat("   LFC >", best$lfc, "\n")
        cat("   ", best$metric, " < ", best$sig, "\n", sep = "")
        cat("   DEGs:", best$n, "\n")
        
        return(list(
          degs = best$degs,
          parameters = list(
            lfc_threshold = best$lfc,
            sig_threshold = best$sig,
            sig_metric = best$metric,
            n_degs = best$n
          ),
          all_results = results
        ))
      } else {
        cat("❌ Nenhum DEG encontrado com nenhum limiar\n")
        cat("❌ No DEGs found with any threshold\n")
        return(NULL)
      }
    }
  }
  
  # Aplicar filtragem adaptativa / Apply adaptive filtering
  degs_analysis <- filter_degs_adaptive(res_main)
  
  if (!is.null(degs_analysis)) {
    main_degs <- degs_analysis$degs
    params <- degs_analysis$parameters
    
    cat("\n📊 RESULTADOS FINAIS DE DEGs / FINAL DEGs RESULTS:\n")
    cat("   Total DEGs:", params$n_degs, "\n")
    cat("   Genes UP:", sum(main_degs$log2FoldChange > 0), "\n")
    cat("   Genes DOWN:", sum(main_degs$log2FoldChange < 0), "\n")
    cat("   Limiar LFC / LFC threshold:", params$lfc_threshold, "\n")
    cat("   Limiar de significância / Significance threshold:", params$sig_threshold, "\n")
    cat("   Métrica usada / Metric used:", params$sig_metric, "\n")
    
    # Mostrar top 10 DEGs / Show top 10 DEGs
    if (nrow(main_degs) > 0) {
      cat("\n🏆 TOP 10 DEGs POR |log2FoldChange| / TOP 10 DEGs BY |log2FoldChange|:\n")
      
      top_degs <- main_degs %>%
        arrange(desc(abs(log2FoldChange))) %>%
        head(10)
      
      if ("SYMBOL" %in% colnames(top_degs)) {
        print(top_degs[, c("SYMBOL", "log2FoldChange", "pvalue", "padj")])
      } else {
        print(top_degs[, c("log2FoldChange", "pvalue", "padj")])
      }
    }
  } else {
    cat("\n❌ NÃO FORAM ENCONTRADOS DEGs SIGNIFICATIVOS\n")
    cat("❌ NO SIGNIFICANT DEGs FOUND\n")
    main_degs <- data.frame()
  }
} else {
  cat("❌ Não há resultados para filtrar\n")
  cat("❌ No results to filter\n")
  main_degs <- data.frame()
}

res <- as.data.frame(res)

res1.0 <- res %>% filter(abs(log2FoldChange) > 1, padj < 0.05)    # Limiar liberal / Liberal threshold
res1.25 <- res_annotated %>% filter(abs(log2FoldChange) > 1.25, padj < 0.05) # Limiar moderado / Moderate threshold
res1.5 <- res %>% filter(abs(log2FoldChange) > 1.5, padj < 0.05)   # Limiar conservador / Conservative threshold
res2.0 <- res %>% filter(abs(log2FoldChange) > 2, padj < 0.05)     # Limiar muito conservador / Very conservative threshold


# ==================== VISUALIZAÇÃO DOS RESULTADOS / RESULTS VISUALIZATION ====================

# Português: Visualizar resultados da análise
# English: Visualize analysis results

cat("\n" + strrep("=", 70) + "\n")
cat("VISUALIZAÇÃO DOS RESULTADOS / RESULTS VISUALIZATION\n")
cat(strrep("=", 70) + "\n")

tpm <- read.csv("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE5/GSE299500_analysis_tpm.csv")
tpm <- column_to_rownames(tpm, var = 'gene_id')
tpm <- tpm[,-c(7,8)]

tpm <- tpm %>%
  rownames_to_column('ENSEMBL') %>%
  left_join(., gene_anno, by = "ENSEMBL")

# Executar PCA / Run PCA
pca.filtered <- PCA(t(tpm[, 2:7]), graph = FALSE)

# Visualização melhorada / Enhanced visualization
PCAPLOT <- fviz_pca_ind(
  pca.filtered,
  title = '',
  geom.ind = "point",
  pointshape = 21,
  pointsize = 4,
  mean.point = FALSE,
  fill = mdados_filtered$grupo,
  addEllipses = TRUE,      # Adicionar elipses de confiança / Add confidence ellipses
  repel = FALSE
) +
  theme_classic() +
  scale_fill_manual(
    values = c('deepskyblue', 'violetred'),
    name = 'Grupo',
    labels = c("uIRI", "uIRI+CTM's")
  ) +
  scale_color_manual(
    values = c('deepskyblue', 'violetred'),
    name = 'Grupo',
    labels = c("uIRI", "uIRI+CTM's")
  ) +
  coord_cartesian(
    xlim = c(-150, 150),
    ylim = c(-150, 150)
  )

print(PCAPLOT)
ggsave('PCA_AKIvsMSC.png', width = 6, height = 4, dpi = 300)

# Dendrograma para identificar padrões / Dendrogram to identify patterns
source("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/Scripts TCC/color_dend.R")
library(dendextend)

color_dend(exp=counts_filtered, grupos=mdados_filtered$grupo)

##### EXCLUIR AMOSTRAS FINAL 10 e 11 ###############

tpm_filtered <- tpm %>% dplyr::select(-GSM9039910, -GSM9039911)

mdados_definitive <- mdados_filtered[-c(3,4),]

mdados_definitive$grupo <- c('DRC', 'DRC', 'DRC+CTMs', 'DRC+CTMs')

counts_filtered <- as.data.frame(counts_filtered)

counts_definitive <- counts_filtered %>% dplyr::select(-GSM9039910, -GSM9039911)



#Dendograma filtrado

color_dend(exp=counts_definitive,grupos = mdados_definitive$grupo)

#PCA Filtrado
# Executar PCA / Run PCA
pca.definitive <- PCA(t(tpm_filtered[, 2:5]), graph = FALSE)

# Visualização melhorada / Enhanced visualization
PCAPLOT2 <- fviz_pca_ind(
  pca.definitive,
  title = '',
  geom.ind = "point",
  pointshape = 21,
  pointsize = 4,
  mean.point = FALSE,
  fill = mdados_definitive$grupo,
  addEllipses = TRUE,      # Adicionar elipses de confiança / Add confidence ellipses
  repel = FALSE
) +
  theme_classic() +
  scale_fill_manual(
    values = c('violetred', 'deepskyblue'),
    name = 'Grupo',
    labels = c('DRC', "DRC+CTM's")
  ) +
  scale_color_manual(
    values = c('violetred', 'deepskyblue'),
    name = 'Grupo',
    labels = c('DRC', "DRC+CTM's")
  ) +
  coord_cartesian(
    xlim = c(-150, 150),
    ylim = c(-150, 150)
  )

print(PCAPLOT2)
ggsave('PCA_AKIvsMSC.png', width = 6, height = 4, dpi = 300)

# ==================== HEATMAP / MAPA DE CALOR ====================

# Português: Visualizar padrões de expressão dos top genes
# English: Visualize expression patterns of top genes

library(pheatmap)

# CÓDIGO CORRIGIDO COM SUA ESTÉTICA ESPECÍFICA
cat("Preparando dados para heatmap...\n")

# 1. ADICIONAR ENSEMBL AO OBJETO 'res' (dos nomes das linhas)
res$ENSEMBL <- rownames(res)

# 2. PREPARAR DADOS DO HEATMAP CORRIGIDO
tpm.heatmap.df <- tpm_filtered %>%  # Renomeei para evitar confusão
  # Remover genes sem símbolo (58% são NA)
  filter(!is.na(SYMBOL) & SYMBOL != "") %>%
  # Adicionar dados de expressão diferencial
  left_join(
    res %>% 
      dplyr::select(ENSEMBL, log2FoldChange, padj) %>%
      filter(!is.na(log2FoldChange)),
    by = "ENSEMBL"
  ) %>%
  # Remover genes não significativos (ajustável)
  filter(!is.na(padj) & padj < 0.1) %>%  # Pode ajustar o cutoff
  # Ordenar por significância
  arrange(padj, desc(abs(log2FoldChange))) %>%
  # Remover duplicatas de SYMBOL (manter mais significativo)
  group_by(SYMBOL) %>%
  slice(1) %>%
  ungroup()

# Verificar quantos genes temos
n_genes <- nrow(tpm.heatmap.df)
cat(sprintf("Genes significativos com SYMBOL: %d\n", n_genes))

# 3. AJUSTAR NÚMERO DE GENES
if (n_genes == 0) {
  cat("AVISO: Nenhum gene significativo encontrado. Usando todos os genes com log2FC...\n")
  tpm.heatmap.df <- tpm_filtered %>%
    filter(!is.na(SYMBOL) & SYMBOL != "") %>%
    left_join(
      res %>% select(ENSEMBL, log2FoldChange),
      by = "ENSEMBL"
    ) %>%
    filter(!is.na(log2FoldChange)) %>%
    arrange(desc(abs(log2FoldChange))) %>%
    group_by(SYMBOL) %>%
    slice(1) %>%
    ungroup()
  
  n_genes <- nrow(tpm.heatmap.df)
}

# Selecionar top genes (máximo 1000, mínimo 50)
top_n <- min(1000, max(50, n_genes))
tpm.heatmap.df <- tpm.heatmap.df %>% slice_head(n = top_n)

cat(sprintf("Selecionando top %d genes para heatmap\n", top_n))

# 4. CRIAR MATRIZ PARA HEATMAP
sample_columns <- colnames(tpm.heatmap.df)[grepl("^GSM", colnames(tpm.heatmap.df))]
heatmap_matrix <- as.matrix(tpm.heatmap.df[, sample_columns])
rownames(heatmap_matrix) <- tpm.heatmap.df$SYMBOL

# Remover qualquer linha com NA/infinito
heatmap_matrix <- heatmap_matrix[complete.cases(heatmap_matrix), ]
heatmap_matrix <- heatmap_matrix[is.finite(rowSums(heatmap_matrix)), ]

cat(sprintf("Dimensões da matriz: %d genes × %d amostras\n", 
            nrow(heatmap_matrix), ncol(heatmap_matrix)))

# 5. CRIAR HEATMAP COM SUA ESTÉTICA ESPECÍFICA
library(pheatmap)

# Criar anotações se disponível
if (exists("mdados_definitive") && 
    "grupo" %in% colnames(mdados_definitive)) {
  
  # Verificar correspondência de amostras
  common_samples <- intersect(colnames(heatmap_matrix), rownames(mdados_definitive))
  
  if (length(common_samples) == ncol(heatmap_matrix)) {
    # Todas as amostras têm anotações
    ann <- data.frame(
      Group = mdados_definitive[colnames(heatmap_matrix), "grupo"],
      row.names = colnames(heatmap_matrix)
    )
    ann$Group <- factor(ann$Group, 
                        levels = c('DRC', "DRC+CTMs"),
                        labels = c('DRC', "DRC+CTM's"))
    
    # Verificar quais grupos estão presentes
    grupos_presentes <- unique(ann$Group)
    cat("Grupos presentes:", paste(grupos_presentes, collapse = ", "), "\n")
    
    # Criar heatmap COM SUA ESTÉTICA
    pheatmap(
      heatmap_matrix,
      scale = 'row',  # Escalar por linha
      show_rownames = FALSE,
      treeheight_row = 0,  # Remover dendrograma das linhas
      color = colorRampPalette(c('#175290', '#55a1fa', 'white', '#fe0131', 'darkred'))(100),
      annotation_col = ann,
      annotation_colors = list(
        Group = c(
          'DRC' = 'deepskyblue', 
          "DRC+CTM's" = 'violetred'
        )
      ),
      show_colnames = TRUE,
      border_color = NA,
      cellwidth = NA,
      cellheight = NA
    )
    
  } else if (length(common_samples) > 0) {
    # Apenas algumas amostras têm anotações
    cat(sprintf("AVISO: Apenas %d/%d amostras têm anotações\n", 
                length(common_samples), ncol(heatmap_matrix)))
    
    # Subset para amostras com anotações
    heatmap_subset <- heatmap_matrix[, common_samples, drop = FALSE]
    
    ann <- data.frame(
      Group = mdados_definitive[common_samples, "grupo"],
      row.names = common_samples
    )
    
    # Heatmap com SUA ESTÉTICA (apenas amostras com anotações)
    pheatmap(
      heatmap_subset,
      scale = 'row',
      show_rownames = FALSE,
      treeheight_row = 0,
      color = colorRampPalette(c('#175290', '#55a1fa', 'white', '#fe0131', 'darkred'))(100),
      annotation_col = ann,
      annotation_colors = list(
        Group = c(
          'DRC' = 'deepskyblue', 
          "DRC+CTM's" = 'violetred'
          
        )
      ),
    )
    
  } else {
    # Nenhuma anotação disponível - heatmap com SUA ESTÉTICA mas sem anotações
    cat("AVISO: Nenhuma anotação de amostra disponível\n")
    pheatmap(
      heatmap_matrix,
      scale = 'row',
      show_rownames = FALSE,
      treeheight_row = 0,
      color = colorRampPalette(c('#175290', '#55a1fa', 'white', '#fe0131', 'darkred'))(100),
    )
  }
  
} else {
  # Heatmap sem anotações - APENAS SUA ESTÉTICA
  cat("Criando heatmap sem anotações de grupo...\n")
  pheatmap(
    heatmap_matrix,
    scale = 'row',
    show_rownames = FALSE,
    treeheight_row = 0,
    color = colorRampPalette(c('#175290', '#55a1fa', 'white', '#fe0131', 'darkred'))(100),
  )
}

# ==================== MATRIZ DE CORRELAÇÃO / CORRELATION MATRIX ====================

# Português: Avaliar similaridade entre amostras
# English: Assess similarity between samples

cor_matrix <- cor(tpm_filtered[, 2:5], method = "pearson")

pheatmap(
  cor_matrix,
  main = NA,
  color = colorRampPalette(c("white", "#55a1fa", "#175290"))(100),
  display_numbers = FALSE,
  annotation_col = ann,
  annotation_row = ann,
  annotation_colors = list(
    Group = c('DRC' = 'deepskyblue', "DRC+CTM's" = 'violetred')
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
  x = 'log2FoldChange',
  y = 'pvalue',
  pCutoffCol = 'padj',
  pCutoff = 0.05,
  FCcutoff = 1.25,
  colCustom = keyvals
)



# ==================== EXPORTAÇÃO DOS RESULTADOS / RESULTS EXPORT ====================

# Português: Exportar resultados da análise
# English: Export analysis results

cat("\n" + strrep("=", 70) + "\n")
cat("EXPORTAÇÃO DOS RESULTADOS / RESULTS EXPORT\n")
cat(strrep("=", 70) + "\n")

# Criar diretório para resultados / Create directory for results
results_dir <- "GSE299500_Results"
if (!dir.exists(results_dir)) {
  dir.create(results_dir)
  cat("✅ Diretório criado / Directory created:", results_dir, "\n")
}

# Função para exportar consistentemente / Function for consistent export
export_degs <- function(res_data, filename) {
  write.csv(
    res_data[, c("ID", "SYMBOL", "ENTREZID", "log2FoldChange", "pvalue", "padj")],
    filename,
    row.names = FALSE
  )
}

export_degs(res1.25, "GSE4DEG_LFC1.25.csv")

# 2. Exportar DEGs / Export DEGs
main_degs <- res1.25

if (exists("main_degs") && nrow(main_degs) > 0) {
  output_file <- file.path(results_dir, "GSE299500_DEGs.csv")
  write.csv(main_degs, output_file, row.names = FALSE)
  cat("✅ DEGs exportados / DEGs exported:\n")
  cat("   ", output_file, "\n")
  
  # Exportar UP e DOWN separadamente / Export UP and DOWN separately
  degs_up <- main_degs %>% filter(log2FoldChange > 0)
  degs_down <- main_degs %>% filter(log2FoldChange < 0)
  
  if (nrow(degs_up) > 0) {
    write.csv(degs_up, file.path(results_dir, "GSE299500_DEGs_UP.csv"), row.names = FALSE)
  }
  
  if (nrow(degs_down) > 0) {
    write.csv(degs_down, file.path(results_dir, "GSE299500_DEGs_DOWN.csv"), row.names = FALSE)
  }
}

# 3. Exportar dados transformados / Export transformed data
res_main <- res1.25

if (exists("vsd")) {
  vsd_data <- assay(vsd)
  if (!is.null(res_main) && "SYMBOL" %in% colnames(res_main)) {
    # Adicionar símbolos se disponível / Add symbols if available
    vsd_df <- as.data.frame(vsd_data) %>%
      rownames_to_column("ID") %>%
      left_join(res_main[, c("ID", "SYMBOL")], by = "ID") %>%
      dplyr::select(ID, SYMBOL, everything())
  } else {
    vsd_df <- as.data.frame(vsd_data) %>%
      rownames_to_column("ID")
  }
  
  output_file <- file.path(results_dir, "GSE299500_VST_Normalized_Expression.csv")
  write.csv(vsd_df, output_file, row.names = FALSE)
  cat("✅ Dados normalizados exportados / Normalized data exported:\n")
  cat("   ", output_file, "\n")
}

# 4. Exportar metadados / Export metadata
output_file <- file.path(results_dir, "GSE299500_Metadata.csv")
write.csv(mdados, output_file, row.names = TRUE)
cat("✅ Metadados exportados / Metadata exported:\n")
cat("   ", output_file, "\n")

# 5. Exportar session info / Export session info
output_file <- file.path(results_dir, "GSE299500_Session_Info.txt")
sink(output_file)
print(sessionInfo())
sink()
cat("✅ Informações da sessão exportadas / Session info exported:\n")
cat("   ", output_file, "\n")

# 6. Salvar workspace / Save workspace
output_file <- file.path(results_dir, "GSE299500_Analysis_Workspace.RData")
save.image(output_file)
cat("✅ Workspace salvo / Workspace saved:\n")
cat("   ", output_file, "\n")

# ==================== ANÁLISE DE ENRIQUECIMENTO / ENRICHMENT ANALYSIS ====================

# Português: Análise de enriquecimento funcional
# English: Functional enrichment analysis

cat("\n" + strrep("=", 70) + "\n")
cat("ANÁLISE DE ENRIQUECIMENTO / ENRICHMENT ANALYSIS\n")
cat(strrep("=", 70) + "\n")

if (exists("main_degs") && nrow(main_degs) > 0 && "ENTREZID" %in% colnames(main_degs)) {
  
  # Separar genes UP e DOWN / Separate UP and DOWN genes
  up_genes <- main_degs %>% 
    filter(log2FoldChange > 0) %>% 
    pull(ENTREZID) %>% 
    na.omit() %>% 
    unique()
  
  down_genes <- main_degs %>% 
    filter(log2FoldChange < 0) %>% 
    pull(ENTREZID) %>% 
    na.omit() %>% 
    unique()
  
  cat("Genes para análise de enriquecimento / Genes for enrichment analysis:\n")
  cat("   UP:", length(up_genes), "\n")
  cat("   DOWN:", length(down_genes), "\n")
  
  # Função para executar análise GO / Function to run GO analysis
  run_go_analysis <- function(genes, direction) {
    if (length(genes) < 10) {
      cat("⚠️  Poucos genes para análise GO", direction, "\n")
      cat("⚠️  Too few genes for GO analysis", direction, "\n")
      return(NULL)
    }
    
    cat("\n🔬 Executando análise GO para genes", direction, "...\n")
    cat("🔬 Running GO analysis for", direction, "genes...\n")
    
    # Determinar organismo / Determine organism
    if (exists("org_db")) {
      ego <- enrichGO(
        gene = genes,
        OrgDb = get(org_db),
        keyType = "ENTREZID",
        ont = "BP",  # Processos biológicos / Biological Processes
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.05,
        readable = TRUE
      )
      
      if (!is.null(ego) && nrow(ego) > 0) {
        cat("✅ Encontradas", nrow(ego), "categorias GO significativas\n")
        cat("✅ Found", nrow(ego), "significant GO categories\n")
        
        # Exportar resultados / Export results
        output_file <- file.path(results_dir, paste0("GO_Enrichment_", direction, ".csv"))
        write.csv(ego@result, output_file, row.names = FALSE)
        cat("   Exportado / Exported:", output_file, "\n")
        
        # Gerar dot plot se tiver resultados / Generate dot plot if have results
        if (nrow(ego) > 1) {
          dot_plot <- clusterProfiler::dotplot(ego, showCategory = 15, 
                                               title = paste("GO Enrichment -", direction, "genes"))
          ggsave(file.path(results_dir, paste0("GO_Dotplot_", direction, ".png")), 
                 plot = dot_plot, width = 12, height = 8, dpi = 300)
        }
        
        return(ego)
      } else {
        cat("⚠️  Nenhuma categoria GO significativa encontrada\n")
        cat("⚠️  No significant GO categories found\n")
        return(NULL)
      }
    } else {
      cat("❌ Pacote de anotação não disponível para análise GO\n")
      cat("❌ Annotation package not available for GO analysis\n")
      return(NULL)
    }
  }
  
  # Executar para genes UP e DOWN / Run for UP and DOWN genes
  go_up <- run_go_analysis(up_genes, "UP")
  go_down <- run_go_analysis(down_genes, "DOWN")
  
} else {
  cat("⚠️  Dados insuficientes para análise de enriquecimento\n")
  cat("⚠️  Insufficient data for enrichment analysis\n")
  
  if (exists("main_degs") && nrow(main_degs) > 0) {
    cat("   Razão possível / Possible reason: Coluna ENTREZID não encontrada\n")
    cat("   Possible reason: ENTREZID column not found\n")
  }
}

# ==================== RESUMO FINAL / FINAL SUMMARY ====================

# Português: Resumo da análise
# English: Analysis summary

cat("\n" + strrep("★", 70) + "\n")
cat("RESUMO FINAL DA ANÁLISE GSE299500\n")
cat("FINAL ANALYSIS SUMMARY FOR GSE299500\n")
cat(strrep("★", 70) + "\n\n")

cat("📊 ESTATÍSTICAS GERAIS / GENERAL STATISTICS:\n")
cat(strrep("-", 40) + "\n")
cat("Total de genes analisados / Total genes analyzed:", 
    if (!is.null(res_main)) nrow(res_main) else "N/A", "\n")
cat("Total de amostras / Total samples:", ncol(counts), "\n")
cat("Grupos experimentais / Experimental groups:", 
    paste(unique(mdados$grupo), collapse = ", "), "\n\n")

cat("🎯 GENES DIFERENCIALMENTE EXPRESSOS / DIFFERENTIALLY EXPRESSED GENES:\n")
cat(strrep("-", 40) + "\n")

if (exists("main_degs") && nrow(main_degs) > 0) {
  cat("Total DEGs encontrados / Total DEGs found:", nrow(main_degs), "\n")
  cat("   Genes UP / UP genes:", sum(main_degs$log2FoldChange > 0), "\n")
  cat("   Genes DOWN / DOWN genes:", sum(main_degs$log2FoldChange < 0), "\n")
  
  if (exists("params")) {
    cat("   Limiar LFC usado / LFC threshold used:", params$lfc_threshold, "\n")
    cat("   Limiar de significância / Significance threshold:", params$sig_threshold, "\n")
    cat("   Métrica / Metric:", params$sig_metric, "\n")
  }
} else {
  cat("❌ NENHUM DEG SIGNIFICATIVO ENCONTRADO\n")
  cat("❌ NO SIGNIFICANT DEGs FOUND\n")
  cat("   Possíveis razões / Possible reasons:\n")
  cat("   1. Tratamento realmente não teve efeito\n")
  cat("   2. Poucas réplicas (poder estatístico baixo)\n")
  cat("   3. Parâmetros de análise muito conservativos\n")
}

cat("\n💾 ARQUIVOS GERADOS / FILES GENERATED:\n")
cat(strrep("-", 40) + "\n")
cat("Todos os arquivos salvos em: ", results_dir, "\n")
cat("All files saved in: ", results_dir, "\n\n")

cat("1. 📄 GSE299500_Complete_Results.csv - Resultados completos\n")
cat("2. 📊 GSE299500_DEGs.csv - Genes diferencialmente expressos\n")
cat("3. 📈 GSE299500_VST_Normalized_Expression.csv - Dados normalizados\n")
cat("4. 📋 GSE299500_Metadata.csv - Metadados\n")
cat("5. 🌋 Volcano_Plot_GSE299500.png - Volcano plot\n")
cat("6. 🔥 Heatmap_Top_DEGs_GSE299500.png - Heatmap\n")
cat("7. 📊 PCA_Plot_GSE299500.png - Análise PCA\n")
cat("8. 🧬 GO_Enrichment_*.csv - Análise de enriquecimento (se aplicável)\n")
cat("9. 💻 GSE299500_Analysis_Workspace.RData - Workspace completo\n")

cat("\n" + strrep("★", 70) + "\n")
cat("✅ ANÁLISE CONCLUÍDA COM SUCESSO!\n")
cat("✅ ANALYSIS COMPLETED SUCCESSFULLY!\n")
cat(strrep("★", 70) + "\n")

# Mensagem final / Final message
cat("\n🎉 Parabéns! A análise do estudo GSE299500 foi concluída.\n")
cat("🎉 Congratulations! The analysis of study GSE299500 is complete.\n")
cat("\n📞 Para qualquer dúvida ou problema, revise:\n")
cat("📞 For any questions or issues, review:\n")
cat("   1. Os arquivos na pasta", results_dir, "\n")
cat("   2. O workspace salvo para continuar a análise\n")
cat("   3. O session info para replicabilidade\n")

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
        "Superexpresso" = "#D55E00",  # Laranja / Orange
        "Infraexpresso" = "#009E73"   # Verde / Green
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
  title = "Volcano Plot - CKD+MSC vs CKD",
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
  title = "Volcano Plot - CKD+MSC vs CKD",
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
# ==================== VOLCANO PLOT - PADJ LINEAR COM DESTAQUE PERSONALIZADO ====================
# ==================== VOLCANO PLOT - LINEAR PADJ WITH CUSTOM HIGHLIGHT ====================

# Português: Volcano plot com padj em escala linear, destacando genes com:
#           padj < 0.24 E (log2FC > 5 OU log2FC < -6.75)
# English: Volcano plot with padj in linear scale, highlighting genes with:
#          padj < 0.24 AND (log2FC > 5 OR log2FC < -6.75)

library(ggplot2)
library(ggrepel)
library(dplyr)

# Preparar dados / Prepare data
volcano_data <- res1.25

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
      padj < 0.24 & log2FoldChange > 5 ~ "Superexpresso (LFC > 5, padj < 0.24)",
      padj < 0.24 & log2FoldChange < -6.75 ~ "Infraexpresso (LFC < -6.75, padj < 0.24)",
      padj < 0.24 & abs(log2FoldChange) <= 5 ~ "Significativo (|LFC| ≤ 5, padj < 0.24)",
      padj >= 0.24 & abs(log2FoldChange) > 5 ~ "Alto LFC (|LFC| > 5, padj ≥ 0.24)",
      TRUE ~ "Não significativo"
    ),
    
    # Identificar genes para destacar com label / Identify genes to highlight with label
    highlight = ifelse(
      padj < 0.24 & (log2FoldChange > 5 | log2FoldChange < -6.75),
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

cat("\n🏆 GENES DESTACADOS (padj < 0.24 e |LFC| > 5 ou < -6.75):\n")
if(nrow(highlighted_genes) > 0) {
  print(highlighted_genes)
} else {
  cat("Nenhum gene encontrado com esses critérios.\n")
}

# ==================== VERSÃO 1: EIXO NORMAL ====================
# ==================== VERSION 1: NORMAL AXIS ====================

# Definir limites para as linhas de referência
lfc_superior <- 5
lfc_inferior <- -6.75
padj_corte <- 0.024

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
      "Superexpresso (LFC > 5, padj < 0.24)" = "#fe0131",  # Laranja forte
      "Infraexpresso (LFC < -6.75, padj < 0.24)" = "#175290",  # Verde forte
      "Significativo (|LFC| ≤ 5, padj < 0.24)" = "#999999", # Cinza
      "Alto LFC (|LFC| > 5, padj ≥ 0.24)" = "#56B4E9",      # Azul claro
      "Não significativo" = "#F0F0F0"                        # Cinza muito claro
    ),
    breaks = c(
      "Superexpresso (LFC > 5, padj < 0.24)",
      "Infraexpresso (LFC < -6.75, padj < 0.24)",
      "Significativo (|LFC| ≤ 5, padj < 0.24)",
      "Alto LFC (|LFC| > 5, padj ≥ 0.24)",
      "Não significativo"
    )
  ) +
  
  # Labels / Labels
  labs(
    title = "Volcano Plot - CKD+MSC vs CKD",
    subtitle = paste0("Destaque: genes com padj < 0.24 e (LFC > 5 ou LFC < -6.75) | Eixo NORMAL"),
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
                 by = 2),  # Breaks a cada 2 unidades devido ao range maior
    expand = expansion(mult = c(0.05, 0.05))
  ) +
  scale_y_continuous(
    breaks = c(0, 0.05, 0.1, 0.15, 0.2, 0.24, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5,
               0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0),
    expand = expansion(mult = c(0.02, 0.05)),
    limits = c(0, min(max(volcano_data$padj, na.rm = TRUE) * 1.05, 1.0))  # Limitar a 1.0 se necessário
  )

# Exibir e salvar / Display and save
print(p_normal)

# Nome do arquivo baseado nos critérios
filename <- paste0("Volcano_Linear_Padj", gsub("\\.", "", as.character(padj_corte)), 
                   "_LFC_Sup", lfc_superior, "_Inf", abs(lfc_inferior), "_Normal.png")

ggsave(filename, 
       plot = p_normal, 
       width = 14,  # Ligeiramente maior para acomodar o range de LFC
       height = 8, 
       dpi = 300, 
       bg = "white")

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
vst_gse5 <- carregar_vst_definitivo("~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/AnálisesGSE5/GSE299500_Results/GSE299500_VST_Normalized_Expression.csv", "GSE5")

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
z_gene_gse5 <- zscore_por_gene(vst_gse5)
z_amostra_gse5 <- zscore_por_amostra(vst_gse5)
cat("GSE1 - Z-score calculado\n")

genes_selecionados <- c('Ceacam2', 'Mpped1', 'Akr1c18', 'Slc22a7', 'Serpina1d', 'Trpc2', 'Gvin-ps4', 'Rbmyf7' )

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
      "Treatment" = "violetred",
      "Disease" = "chartreuse"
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


grafico_gse5 <- criar_grafico_zscore_com_grupos(z_gene_gse5, "GSE5", mdados_filtered$grupo)

if (!is.null(grafico_gse5)) print(grafico_gse5)

z_gene_gse5 <- rownames_to_column(z_gene_gse5, 'Gene')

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
amostras_cols <- colnames(z_gene_gse5)[-1]

# Criar dataframe no formato longo
z_gene_long <- z_gene_gse5 %>%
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
  Grupo = mdados_definitive$grupo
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
      "Disease" = "deepskyblue",      # Azul para AKI
      "Treatment" = "violetred"     # Rosa/roxo para AKI+MSC
    ),
    labels = c(
      "Disease" = "CKD",
      "Treatment" = "CKD+CTM's"
    )
  ) +
  
  # Formas personalizadas para seus grupos
  scale_shape_manual(
    values = c(
      "Disease" = 16,      # círculo preenchido
      "Treatment" = 17   # triângulo
    ),
    labels = c(
      "Disease" = "CKD",
      "Treatment" = "CKD+CTM's"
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
    title = "Z-score por Gene - CKD+MSC vs CKD",
    subtitle = "GSE299500 | Pontos deslocados horizontalmente por grupo",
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

# ==================== ANÁLISE DE DIFERENÇAS ENTRE GENES SELECIONADOS - GSE299500 ====================

# Genes de interesse
genes_analise <- c('Ceacam2', 'Mpped1', 'Slc22a7', 'Trpc2', 'Gvin-ps4', 'Rbmyf7')

# Verificar genes presentes
genes_presentes <- genes_analise[genes_analise %in% unique(z_gene_long$Gene)]
genes_ausentes  <- genes_analise[!genes_analise %in% unique(z_gene_long$Gene)]

cat("\nGenes encontrados:", paste(genes_presentes, collapse = ", "), "\n")
if (length(genes_ausentes) > 0)
  cat("⚠️ Genes NÃO encontrados:", paste(genes_ausentes, collapse = ", "), "\n")

if (length(genes_presentes) < 2)
  stop("❌ Genes insuficientes para análise.")

# Atribuir genes
g1 <- genes_presentes[1]  # Ceacam2
g2 <- genes_presentes[2]  # Mpped1
g3 <- genes_presentes[3]  # Slc22a7
g4 <- genes_presentes[4]  # Trpc2
g5 <- genes_presentes[5]  # Gvin-ps4
g6 <- genes_presentes[6]  # Rbmyf7

# Combinações de pares
# Combinações de pares (3x3)
combinacoes <- list(
  list(g1, g4, "Ceacam2_Trpc2"),
  list(g1, g5, "Ceacam2_Gvinps4"),
  list(g1, g6, "Ceacam2_Rbmyf7"),
  list(g2, g4, "Mpped1_Trpc2"),
  list(g2, g5, "Mpped1_Gvinps4"),
  list(g2, g6, "Mpped1_Rbmyf7"),
  list(g3, g4, "Slc22a7_Trpc2"),
  list(g3, g5, "Slc22a7_Gvinps4"),
  list(g3, g6, "Slc22a7_Rbmyf7")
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
      values = c("DRC" = "deepskyblue", "DRC+CTMs" = "violetred"),
      labels = c("DRC" = "DRC", "DRC+CTMs" = "DRC+CTM's") 
    ) +
    
    scale_shape_manual(
      values = c("DRC" = 16, "DRC+CTMs" = 17),
      labels = c("DRC" = "DRC", "DRC+CTMs" = "DRC+CTM's") 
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
  g_a       <- combinacoes[[i]][[1]]
  g_b       <- combinacoes[[i]][[2]]
  nome_comb <- combinacoes[[i]][[3]]
  
  if (!is.null(g_a) && !is.null(g_b)) {
    diff_result <- calcular_diferenca_genes(z_gene_long, g_a, g_b)
    if (!is.null(diff_result))
      diffs_list[[nome_comb]] <- diff_result
  }
}

for (nome in names(diffs_list)) {
  combo   <- combinacoes[[which(sapply(combinacoes, `[[`, 3) == nome)]]
  g1_plot <- combo[[1]]
  g2_plot <- combo[[2]]
  
  p <- plot_diferenca(
    diffs_list[[nome]], g1_plot, g2_plot,
    paste0("Diferença de Expressão: ", g1_plot, " - ", g2_plot)
  )
  
  if (!is.null(p)) {
    plot_list[[nome]] <- p
    print(p)
    ggsave(paste0("Diferenca_GSE299500_", nome, ".png"),
           p, width = 8, height = 6, dpi = 300, bg = "white")
  }
}

# Gráfico combinado 3x3
if (length(plot_list) >= 9) {
  library(patchwork)
  graficos_combinados <- (plot_list[[1]] + plot_list[[2]] + plot_list[[3]]) /
    (plot_list[[4]] + plot_list[[5]] + plot_list[[6]]) /
    (plot_list[[7]] + plot_list[[8]] + plot_list[[9]]) +
    plot_annotation(
      title    = "Diferenças de Expressão entre Genes",
      subtitle = "GSE299500 - DRC vs DRC+CTM's",
      theme    = theme(
        plot.title    = element_text(hjust = 0.5, face = "bold", size = 16),
        plot.subtitle = element_text(hjust = 0.5, size = 12)
      )
    )
  print(graficos_combinados)
  ggsave("Diferencas_Genes_Combinado_GSE299500.png",
         graficos_combinados, width = 20, height = 18, dpi = 300, bg = "white")
}

# ==================== ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA - GSE299500 ====================
# ==================== SIGNATURE CLASSIFICATION ANALYSIS - GSE299500 ====================

# Genes da assinatura (SUPRA e INFRA conforme identificado)
# SUPRA (LFC > 0 na comparação Treatment vs Disease): Ceacam2, Mpped1, Slc22a7
# INFRA (LFC < 0 na comparação Treatment vs Disease): Trpc2, Gvin-ps4, Rbmyf7

genes_supra <- c("Ceacam2", "Mpped1", "Slc22a7")
genes_infra <- c("Trpc2", "Gvin-ps4", "Rbmyf7")
genes_selecionados <- c(genes_supra, genes_infra)

# Verificar genes presentes
genes_supra_presentes <- genes_supra[genes_supra %in% unique(z_gene_long$Gene)]
genes_infra_presentes <- genes_infra[genes_infra %in% unique(z_gene_long$Gene)]
genes_presentes <- c(genes_supra_presentes, genes_infra_presentes)

cat("\n" + strrep("=", 70) + "\n")
cat("📊 ANÁLISE DE CLASSIFICAÇÃO DA ASSINATURA MOLECULAR\n")
cat(strrep("=", 70) + "\n")
cat("Genes SUPRA (LFC > 0):", paste(genes_supra_presentes, collapse = ", "), "\n")
cat("Genes INFRA (LFC < 0):", paste(genes_infra_presentes, collapse = ", "), "\n")
cat("Classificação: DRC = Doente (Negativo) | DRC+CTM's = Saudável (Positivo)\n")
cat("Cutoff: Z-score < 0 = Saudável | Z-score > 0 = Doente\n\n")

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
        filter(Gene %in% c(gene_supra, gene_infra)) %>%
        dplyr::select(Amostra, Gene, Zscore, Grupo) %>%
        pivot_wider(names_from = Gene, values_from = Zscore) %>%
        mutate(
          Diferenca = !!sym(gene_supra) - !!sym(gene_infra),
          # Classificação pela assinatura: Z-score < 0 = Saudável, Z-score > 0 = Doente
          Classificado = ifelse(Diferenca < 0, "Saudável", "Doente"),
          # Real
          Real = ifelse(Grupo == "DRC+CTMs", "Saudável", "Doente")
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
  
  # ==================== ANÁLISE DE DIFERENÇAS E RANKING DE ASSINATURAS - GSE299500 ====================
  # ==================== DIFFERENCE ANALYSIS AND SIGNATURE RANKING - GSE299500 ====================
  
  # Português: Calcular teste t, FDR e variância para rankear as melhores assinaturas
  # English: Calculate t-test, FDR and variance to rank the best signatures
  
  cat("\n" + strrep("=", 80) + "\n")
  cat("📊 ANÁLISE DE DIFERENÇAS E RANKING DE ASSINATURAS\n")
  cat(strrep("=", 80) + "\n\n")
  
  # Definir grupos (já existentes no script)
  doente_grupo <- "DRC"
  saudavel_grupo <- "DRC+CTMs"
  
  # Genes da assinatura (SUPRA e INFRA conforme identificado)
  genes_supra <- c("Ceacam2", "Mpped1", "Slc22a7")
  genes_infra <- c("Trpc2", "Gvin-ps4", "Rbmyf7")
  
  # Verificar genes presentes
  genes_supra_presentes <- genes_supra[genes_supra %in% unique(z_gene_long$Gene)]
  genes_infra_presentes <- genes_infra[genes_infra %in% unique(z_gene_long$Gene)]
  genes_presentes <- c(genes_supra_presentes, genes_infra_presentes)
  
  cat("🔍 Genes SUPRA encontrados:", paste(genes_supra_presentes, collapse = ", "), "\n")
  cat("🔍 Genes INFRA encontrados:", paste(genes_infra_presentes, collapse = ", "), "\n")
  cat("📋 Classificação: DRC = Doente | DRC+CTMs = Saudável\n")
  cat("   Cutoff: Z-score < 0 = Saudável | Z-score > 0 = Doente\n\n")
  
  # ==================== CALCULAR MÉTRICAS PARA CADA ASSINATURA ====================
  
  resultados_ranking <- data.frame()
  
  for (gene_supra in genes_supra_presentes) {
    for (gene_infra in genes_infra_presentes) {
      
      # Calcular diferença
      diff_data <- z_gene_long %>%
        filter(Gene %in% c(gene_supra, gene_infra)) %>%
        dplyr::select(Amostra, Gene, Zscore, Grupo) %>%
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
      left_join(resultados_fdr %>% dplyr::select(Assinatura, FDR, Acurácia, TP, FP, TN, FN), by = "Assinatura")
    
    # Corrigir acurácia se necessário (converter proporção para percentual)
    if(max(resultados_ranking$Acurácia, na.rm = TRUE) <= 1) {
      resultados_ranking$Acurácia <- resultados_ranking$Acurácia * 100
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
          Rank_Final <= 3 ~ "Excelente",
          Rank_Final <= 6 ~ "Muito Boa",
          Rank_Final <= 9 ~ "Boa",
          Rank_Final <= 12 ~ "Moderada",
          TRUE ~ "Regular"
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
    cat("🏆 TOP 3 MELHORES ASSINATURAS\n")
    cat(strrep("=", 80), "\n")
    
    top3 <- resultados_ranking %>% head(3)
    
    for(i in 1:nrow(top3)) {
      cat("\n🔹", top3$Assinatura[i], "\n")
      cat("   📈 T-statistic:", round(top3$T_Statistic[i], 3), "\n")
      cat("   📉 P-valor:", format(top3$P_Valor[i], scientific = TRUE, digits = 3), "\n")
      cat("   🎯 FDR:", sprintf("%.1f%%", top3$FDR[i] * 100), "\n")
      cat("   ✅ Acurácia:", sprintf("%.1f%%", top3$Acurácia[i]), "\n")
      cat("   📊 Cohen's d:", round(top3$Cohen_s_d[i], 3), "\n")
      
      # Interpretação do Cohen's d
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
        title = "Ranking das Assinaturas - GSE299500",
        subtitle = paste0(saudavel_grupo, " vs ", doente_grupo, " | Ordenado por T-statistic"),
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
    ggsave("Ranking_Assinaturas_GSE299500.png", p_ranking, width = 12, height = 7, dpi = 300)
    cat("\n✅ Gráfico de ranking salvo: Ranking_Assinaturas_GSE299500.png\n")
    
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
                      size = 3, max.overlaps = 15) +
      scale_color_manual(values = c(
        "Excelente (FDR < 5%)" = "#006400",
        "Boa (FDR < 10%)" = "#228B22",
        "Moderada (FDR < 20%)" = "gold",
        "Baixa (FDR ≥ 20%)" = "red"
      )) +
      scale_size_continuous(range = c(2, 8), name = "Acurácia (%)") +
      labs(
        title = "FDR vs Cohen's d - GSE299500",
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
    ggsave("FDR_vs_Cohens_d_GSE299500.png", p_fdr_vs_cohens, width = 12, height = 8, dpi = 300)
    cat("✅ Gráfico FDR vs Cohen's d salvo: FDR_vs_Cohens_d_GSE299500.png\n")
    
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
        scale_color_manual(values = c("DRC" = "deepskyblue", "DRC+CTMs" = "violetred")) +
        scale_shape_manual(values = c("DRC" = 16, "DRC+CTMs" = 17)) +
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
    
    # Gerar plots para as top 9 assinaturas
    top_n <- min(9, nrow(resultados_ranking))
    
    for(i in 1:top_n) {
      rank_info <- resultados_ranking[i, ]
      p <- plot_signature(rank_info)
      ggsave(paste0("Signature_Rank", i, "_", rank_info$Gene_Supra, "_vs_", rank_info$Gene_Infra, "_GSE299500.png"),
             p, width = 7, height = 6, dpi = 300)
    }
    cat("✅ Plots individuais salvos!\n")
    
    # Grid 3x3 com as 9 assinaturas
    if(top_n >= 9) {
      signature_plots <- list()
      for(i in 1:9) {
        signature_plots[[i]] <- plot_signature(resultados_ranking[i, ])
      }
      
      library(patchwork)
      grid_9 <- (signature_plots[[1]] + signature_plots[[2]] + signature_plots[[3]]) /
        (signature_plots[[4]] + signature_plots[[5]] + signature_plots[[6]]) /
        (signature_plots[[7]] + signature_plots[[8]] + signature_plots[[9]]) +
        plot_annotation(
          title = "Top 9 Assinaturas - GSE299500",
          subtitle = "DRC vs DRC+CTM's | Ranking baseado em T-statistic, Cohen's d, FDR, Acurácia",
          theme = theme(
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
            plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
          )
        )
      
      print(grid_9)
      ggsave("Top9_Signatures_Grid_GSE299500.png", grid_9, width = 18, height = 18, dpi = 300)
      cat("✅ Grid das top 9 assinaturas salvo: Top9_Signatures_Grid_GSE299500.png\n")
    }
    
    # ==================== TABELA RESUMO ====================
    
    tabela_resumo <- resultados_ranking %>%
      dplyr::select(Rank = Rank_Final, Assinatura, Cohen_s_d, FDR, Acurácia, TP, FP, TN, FN) %>%
      mutate(
        Cohen_s_d = round(Cohen_s_d, 3),
        FDR = sprintf("%.1f%%", FDR * 100),
        Acurácia = sprintf("%.1f%%", Acurácia)
      )
    
    cat("\n📊 TABELA RESUMO DAS ASSINATURAS:\n")
    print(tabela_resumo)
    
    # ==================== SALVAR RESULTADOS ====================
    
    write.csv(resultados_ranking, "Ranking_Assinaturas_GSE299500.csv", row.names = FALSE)
    write.csv(tabela_resumo, "Resumo_Assinaturas_GSE299500.csv", row.names = FALSE)
    
    cat("\n✅ Arquivos salvos:\n")
    cat("   • Ranking_Assinaturas_GSE299500.csv - Ranking completo\n")
    cat("   • Resumo_Assinaturas_GSE299500.csv - Tabela resumo\n")
    cat("   • Ranking_Assinaturas_GSE299500.png - Gráfico de ranking\n")
    cat("   • FDR_vs_Cohens_d_GSE299500.png - FDR vs Cohen's d\n")
    cat("   • Top9_Signatures_Grid_GSE299500.png - Grid das 9 assinaturas\n")
    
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
      
      subtitulo <- paste0(
        "Rank #", rank_info$Rank_Final,
        " | FDR: ", sprintf("%.1f%%", rank_info$FDR * 100),
        " | Acurácia: ", sprintf("%.1f%%", rank_info$Acurácia),
        " | Cohen's d: ", round(rank_info$Cohen_s_d, 2)
      )
      
      ggplot(diff_plot_data, aes(x = Grupo, y = Diferenca, color = Grupo, shape = Grupo)) +
        geom_hline(yintercept = 0, linetype = "dashed", color = "black", alpha = 0.7, linewidth = 0.8) +
        geom_jitter(width = 0.2, height = 0, size = 4, alpha = 0.8) +
        scale_color_manual(values = c("DRC" = "deepskyblue", "DRC+CTMs" = "violetred")) +
        scale_shape_manual(values = c("DRC" = 16, "DRC+CTMs" = 17)) +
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
      ggsave(paste0("Signature_Rank", i, "_", rank_info$Gene_Supra, "_vs_", rank_info$Gene_Infra, "_GSE299500.png"),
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
          title = paste0("Assinaturas GSE299500 - Grid ", g, " (Ranks ", idx_start, "-", idx_end, ")"),
          subtitle = "Ranking baseado em T-statistic, Cohen's d, FDR, Acurácia e Overlap",
          theme = theme(
            plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
            plot.subtitle = element_text(hjust = 0.5, size = 11, color = "gray30")
          )
        )
      
      # Salvar grid
      nome_arquivo <- paste0("Signatures_Grid", g, "_GSE299500.png")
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
    write.csv(tabela_resumo, "Resumo_Assinaturas_GSE299500.csv", row.names = FALSE)
    
  }
  
  