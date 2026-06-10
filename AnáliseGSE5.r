# ==============================================================================
# Análise de RNA-seq: GSE299500 (Nefrologia - Mus musculus)
# RNA-seq Analysis: GSE299500 (Nephrology - Mus musculus)
# ==============================================================================
# Script didático para análise de expressão gênica usando dados de RNA-seq
# Educational script for gene expression analysis using RNA-seq data
# 
# Passos do pipeline / Pipeline steps:
# 1. Instalação e carregamento de pacotes / Package installation and loading
# 2. Preparação da anotação gênica (Ensembl) / Gene annotation preparation (Ensembl)
# 3. Importação de dados quantificados (Salmon) / Quantified data import (Salmon)
# 4. Obtenção de metadados (GEO) / Metadata retrieval (GEO)
# 5. Criação do objeto DESeq2 / DESeq2 object creation
# 6. Análise exploratória (PCA) / Exploratory analysis (PCA)
# 7. Exportação dos resultados / Results export
# 
# Autor: Davi Mattos / Author: Davi Mattos
# Laboratório: Laboratório de Fisiologia Celular e Molecular & Bioinformática / Laboratory: Laboratório de Fisiologia Celular e Molecular & Bioinformática
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. INSTALAÇÃO E CARREGAMENTO DE PACOTES
# 1. PACKAGE INSTALLATION AND LOADING
# ------------------------------------------------------------------------------
# Nota: BiocManager é necessário para instalar pacotes do Bioconductor
# Note: BiocManager is required to install Bioconductor packages

# Instalar pacotes básicos se necessário
# Install basic packages if necessary
if (!require("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Lista de pacotes Bioconductor necessários
# List of required Bioconductor packages
bioc_packages <- c("tximport", "ensembldb", "AnnotationHub", 
                   "DESeq2", "GEOquery")

# Instalar pacotes não instalados
# Install packages that are not installed
for (pkg in bioc_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    BiocManager::install(pkg)
    library(pkg, character.only = TRUE)
  } else {
    library(pkg, character.only = TRUE)
  }
}

cat("✅ Todos os pacotes foram carregados com sucesso! / All packages loaded successfully!\n\n")

# ------------------------------------------------------------------------------
# 2. PREPARAÇÃO DA ANOTAÇÃO GÊNICA (Ensembl)
# 2. GENE ANNOTATION PREPARATION (Ensembl)
# ------------------------------------------------------------------------------
# Importante: Criamos um banco de dados de anotação para mapear transcritos -> genes
# Important: We create an annotation database to map transcripts -> genes

# ==============================================================================
# CRIAR BANCO DE DADOS EnsDb A PARTIR DO GTF
# CREATE EnsDb DATABASE FROM GTF
# ==============================================================================

cat("🔧 Preparando banco de dados Ensembl...\n")
cat("🔧 Preparing Ensembl database...\n")

# Caminho para seu arquivo GTF de Mus musculus
# Nota: Você precisará baixar o arquivo GTF do Ensembl para Mus musculus
gtf_path <- "~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/Mus_musculus.GRCm39.115.gtf.gz"

# Caminho onde o SQLite será salvo
sqlite_path <- "Mus_musculus.GRCm39.115.sqlite"

# Verificar se o arquivo GTF existe
if (!file.exists(gtf_path)) {
  cat("⚠️  Arquivo GTF não encontrado. Baixando do Ensembl...\n")
  cat("⚠️  GTF file not found. Downloading from Ensembl...\n")
  
  # URL do arquivo GTF do Ensembl para Mus musculus
  ensembl_url <- "https://ftp.ensembl.org/pub/release-115/gtf/mus_musculus/Mus_musculus.GRCm39.115.gtf.gz"
  
  tryCatch({
    download.file(ensembl_url, destfile = gtf_path, method = "curl")
    cat("✅ GTF baixado com sucesso!\n")
  }, error = function(e) {
    stop(paste("❌ Erro ao baixar GTF:", e$message, "\nPor favor, baixe manualmente:", ensembl_url))
  })
}

# Verificar se o SQLite já existe
if (!file.exists(sqlite_path)) {
  cat("📦 Criando banco de dados SQLite a partir do GTF...\n")
  cat("📦 Creating SQLite database from GTF...\n")
  cat("⚠️  Esta etapa pode levar vários minutos (10-30 min dependendo do hardware)...\n")
  
  # Criar o banco de dados
  tryCatch({
    # Método 1: Usar ensDbFromGtf diretamente
    ensDbFromGtf(
      gtf = gtf_path,
      outfile = sqlite_path,
      organism = "Mus_musculus",
      genomeVersion = "GRCm39",
      version = 115
    )
    
    cat("✅ Banco de dados criado com sucesso!\n")
    
  }, error = function(e) {
    cat(paste("⚠️  Erro no método 1:", e$message, "\n"))
    cat("🔄 Tentando método alternativo...\n")
    
    # Método 2: Extrair GTF primeiro se for .gz
    if (grepl("\\.gz$", gtf_path)) {
      cat("📦 Extraindo arquivo GTF.gz...\n")
      gunzipped_path <- gsub("\\.gz$", "", gtf_path)
      system(paste("gunzip -c", gtf_path, ">", gunzipped_path))
      gtf_to_use <- gunzipped_path
    } else {
      gtf_to_use <- gtf_path
    }
    
    # Tentar criar com menos exigências
    ensDbFromGtf(
      gtf = gtf_to_use,
      outfile = sqlite_path,
      organism = "Mus musculus",  # Formato diferente
      genomeVersion = "GRCm39",
      version = 115
    )
    
    # Limpar arquivo temporário se criado
    if (exists("gunzipped_path") && file.exists(gunzipped_path)) {
      unlink(gunzipped_path)
    }
    
    cat("✅ Banco de dados criado com método alternativo!\n")
  })
  
} else {
  cat(paste("✅ Banco de dados já existe:", sqlite_path, "\n"))
  file_info <- file.info(sqlite_path)
  cat(paste("📏 Tamanho:", round(file_info$size / 1024 / 1024, 1), "MB\n"))
}

# ------------------------------------------------------------------------------
# AGORA CARREGAR O BANCO DE DADOS
# NOW LOAD THE DATABASE
# ------------------------------------------------------------------------------

cat("\n📂 Carregando banco de dados EnsDb...\n")
tryCatch({
  ensdb <- EnsDb(sqlite_path)
  cat(paste("✅ EnsDb carregado com sucesso!\n"))
  cat(paste("📊 Número de transcritos:", length(transcripts(ensdb)), "\n"))
  cat(paste("📊 Número de genes:", length(genes(ensdb)), "\n"))
}, error = function(e) {
  stop(paste("❌ Erro ao carregar EnsDb:", e$message))
})

# Criar tabela de mapeamento transcrito-gene (tx2gene)
# Create transcript-gene mapping table (tx2gene)
# Esta tabela é essencial para somar contagens no nível do gene
# This table is essential for summing counts at the gene level
tx_data <- transcripts(ensdb, return.type = "DataFrame")
tx2gene <- tx_data[, c("tx_id", "gene_id")]

cat("✅ Banco de dados Ensembl carregado: / Ensembl database loaded:\n")
cat("   - Organismo: Mus musculus / Organism: Mus musculus\n")
cat("   - Versão do genoma: GRCm39 / Genome version: GRCm39\n")
cat("   - Número de transcritos: / Number of transcripts:", nrow(tx2gene), "\n\n")

# ------------------------------------------------------------------------------
# 3. IMPORTAR DADOS QUANTIFICADOS (Salmon)
# 3. IMPORT QUANTIFIED DATA (Salmon)
# ------------------------------------------------------------------------------
# Os arquivos .tabular contêm as contagens de expressão geradas pelo Salmon
# The .tabular files contain expression counts generated by Salmon

# Definir diretório com resultados do Salmon para GSE299500
# Define directory with Salmon results for GSE299500
quants_dir <- "~/Área de trabalho/Alunos/Iniciação Cientifica/Davi/SalmonGSE299500IRA"

# Listar todos os arquivos .tabular (resultados do Salmon)
# List all .tabular files (Salmon results)
quant_files <- list.files(quants_dir, 
                          pattern = "\\.tabular$", 
                          recursive = TRUE, 
                          full.names = TRUE)

# Verificar se encontramos os arquivos
# Check if files were found
if (length(quant_files) == 0) {
  # Tentar encontrar arquivos com outros formatos comuns
  # Try to find files with other common formats
  quant_files <- list.files(quants_dir, 
                            pattern = "\\.sf$|\\.quant\\.sf$|\\.quant$", 
                            recursive = TRUE, 
                            full.names = TRUE)
  
  if (length(quant_files) == 0) {
    stop("❌ Nenhum arquivo de resultados do Salmon encontrado! Verifique o caminho. / No Salmon result files found! Check the path.\n")
  }
}

# Nomear os arquivos com os nomes das amostras
# Name files with sample names
sample_names <- basename(dirname(quant_files))
names(quant_files) <- sample_names

cat("✅ Arquivos do Salmon encontrados: / Salmon files found:\n")
for (i in seq_along(quant_files)) {
  cat(sprintf("   %2d. %s → %s\n", i, sample_names[i], basename(quant_files[i])))
}
cat("\n")

# Importar dados do Salmon usando tximport
# Import Salmon data using tximport
# tximport agrega contagens no nível do gene usando tx2gene
# tximport aggregates counts at gene level using tx2gene
txi <- tximport(quant_files, 
                type = "salmon", 
                tx2gene = tx2gene, 
                ignoreTxVersion = TRUE)

cat("✅ Dados importados com sucesso! / Data imported successfully!\n")
cat("   - Número de genes: / Number of genes:", nrow(txi$counts), "\n")
cat("   - Número de amostras: / Number of samples:", ncol(txi$counts), "\n\n")

# ------------------------------------------------------------------------------
# 4. OBTER METADADOS DO GEO (GSE299500)
# 4. GET METADATA FROM GEO (GSE299500)
# ------------------------------------------------------------------------------
# Os metadados contêm informações sobre as amostras (condições experimentais)
# Metadata contains information about samples (experimental conditions)

my_id <- "GSE299500"
cat("Baixando metadados do GEO para / Downloading metadata from GEO for", my_id, "...\n")

# Baixar dados do GEO
# Download GEO data
tryCatch({
  geo <- getGEO(my_id)
  gse <- geo[[1]]  # Pegar o primeiro elemento (GSE) / Take first element (GSE)
}, error = function(e) {
  cat("⚠️  Tentando método alternativo de download...\n")
  geo <- getGEO(my_id, destdir = tempdir(), GSEMatrix = TRUE)
  gse <- geo[[1]]
})

# Extrair dados fenotípicos
# Extract phenotypic data
pdata <- pData(gse)

# Visualizar informações básicas
# View basic information
cat("✅ Metadados do GEO carregados: / GEO metadata loaded:\n")
cat("   - Estudo: / Study:", my_id, "\n")
cat("   - Título: / Title:", pdata$title[1], "\n")
cat("   - Número de amostras: / Number of samples:", nrow(pdata), "\n")
cat("   - Variáveis disponíveis: / Available variables:\n")
print(colnames(pdata))
cat("\n")

# ------------------------------------------------------------------------------
# 5. PREPARAR DADOS PARA DESeq2
# 5. PREPARE DATA FOR DESeq2
# ------------------------------------------------------------------------------
# Criar objeto de metadados compatível com DESeq2
# Create metadata object compatible with DESeq2

# Verificar se temos informações suficientes sobre as condições
# Check if we have enough information about conditions
cat("Analisando variáveis disponíveis para definir grupos...\n")
cat("Analyzing available variables to define groups...\n")

# Baseado na descrição do GSE299500, temos TRÊS grupos:
# Base on GSE299500 description, we have THREE groups:
# 1. Sham (controle cirúrgico)
# 2. uIRI (renal unilateral ischemia reperfusion injury)
# 3. uIRI + MSC (uIRI com tratamento de células-tronco mesenquimais)

# Verificar colunas que podem conter informação sobre grupos
# Check columns that may contain group information
group_columns <- grep("characteristics|source|description|title", 
                      colnames(pdata), value = TRUE, ignore.case = TRUE)

cat("Colunas para definir grupos: / Columns for defining groups:", paste(group_columns, collapse = ", "), "\n\n")

# Renomear colunas do objeto txi para corresponder aos IDs do GEO
# Rename txi object columns to match GEO IDs
# IMPORTANTE: Verifique se a ordem está correta!
# IMPORTANT: Verify the order is correct!

# Opção 1: Se os nomes das pastas correspondem aos IDs do GEO
# Option 1: If folder names match GEO IDs
if (length(sample_names) == nrow(pdata)) {
  cat("Renomeando amostras para IDs do GEO... / Renaming samples to GEO IDs...\n")
  colnames(txi$counts) <- pdata$geo_accession
  colnames(txi$abundance) <- pdata$geo_accession
  colnames(txi$length) <- pdata$geo_accession
} else {
  cat("⚠️  Número de amostras não corresponde aos metadados. Verifique manualmente.\n")
  cat("⚠️  Number of samples doesn't match metadata. Check manually.\n")
  cat("Amostras Salmon: / Salmon samples:", paste(sample_names, collapse = ", "), "\n")
  cat("Amostras GEO: / GEO samples:", paste(pdata$geo_accession, collapse = ", "), "\n")
  
  # Pedir ao usuário para mapear manualmente
  # Ask user to manually map
  cat("\nPor favor, ajuste manualmente o mapeamento no script.\n")
  cat("Please adjust the mapping manually in the script.\n")
  stop("❌ Mapeamento de amostras requer ajuste manual. / Sample mapping requires manual adjustment.")
}

# Criar data.frame de metadados
# Create metadata data.frame
samples_gsm <- pdata$geo_accession

# Analisar conteúdo das colunas para definir grupos
# Analyze column content to define groups
cat("\nAnalisando conteúdo das colunas para definir grupos experimentais...\n")
cat("Analyzing column content to define experimental groups...\n")

# Exemplo - analisar a coluna characteristics_ch1 (ajuste conforme seus dados)
# Example - analyze characteristics_ch1 column (adjust according to your data)
if ("characteristics_ch1" %in% colnames(pdata)) {
  cat("Conteúdo de characteristics_ch1:\n")
  print(table(pdata$characteristics_ch1))
}

# Baseado na análise manual do GSE299500, defina os grupos apropriadamente
# Based on manual analysis of GSE299500, define groups appropriately
# AJUSTE: Você precisa examinar os metadados reais para definir corretamente
# ADJUST: You need to examine actual metadata to define correctly

metadata <- data.frame(
  geo_accession = samples_gsm,
  row.names = samples_gsm,
  
  # GRUPOS: Sham vs uIRI vs uIRI + MSC
  # GROUPS: Sham vs uIRI vs uIRI + MSC
  condition = ifelse(grepl("sham|control|ctrl", pdata$title, ignore.case = TRUE), "Sham",
                     ifelse(grepl("uirí|uirí|uirí|ischemia|reperfusion|iri|injury|lesion", 
                                  pdata$title, ignore.case = TRUE) & 
                            !grepl("msc|mesenchymal|stem|treatment|tratamento", 
                                   pdata$title, ignore.case = TRUE), "uIRI",
                     ifelse(grepl("msc|mesenchymal|stem", pdata$title, ignore.case = TRUE), "uIRI_MSC", "Unknown"))),
  
  # Incluir outras variáveis relevantes
  # Include other relevant variables
  tissue = ifelse(grepl("kidney|renal", pdata$source_name_ch1, ignore.case = TRUE), "Kidney", "Other"),
  
  # Para referência
  # For reference
  title = pdata$title
)

# Verificar distribuição dos grupos
# Check group distribution
cat("\nDistribuição dos grupos: / Group distribution:\n")
print(table(metadata$condition))

#Excluir Sham, Condição indesejada/irrelevante para a análise
#Exclude Sham, Undesirable/Irrelevant condition for this analysis

metadata <- metadata[-c(7,8),]

print(metadata)

txi$counts <- txi$counts[, rownames(metadata)]

if ("abundance" %in% names(txi)) txi$abundance <- txi$abundance[, rownames(metadata)]
if ("length" %in% names(txi)) txi$length <- txi$length[, rownames(metadata)]

# Converter para fatores (importante para DESeq2)
# Convert to factors (important for DESeq2)
metadata$condition <- factor(metadata$condition, 
                            levels = c("uIRI", "uIRI_MSC"))

# Verificar metadados
# Check metadata
cat("\n✅ Metadados preparados: / Metadata prepared:\n")
print(head(metadata))
cat("\n")

# ------------------------------------------------------------------------------
# 6. ANÁLISE COM DESeq2
# 6. ANALYSIS WITH DESeq2
# ------------------------------------------------------------------------------
# DESeq2 é usado para análise diferencial de expressão gênica
# DESeq2 is used for differential gene expression analysis

cat("Criando objeto DESeqDataSet... / Creating DESeqDataSet object...\n")

# Verificar se temos pelo menos 2 grupos
# Check if we have at least 2 groups
if (length(levels(metadata$condition)) < 2) {
  cat("⚠️  Apenas um grupo encontrado. Ajustando design...\n")
  cat("⚠️  Only one group found. Adjusting design...\n")
  dds <- DESeqDataSetFromTximport(txi, 
                                  colData = metadata, 
                                  design = ~ 1)  # Sem grupos
} else {
  dds <- DESeqDataSetFromTximport(txi, 
                                  colData = metadata, 
                                  design = ~ condition)
}

cat("Executando análise DESeq2... / Running DESeq2 analysis...\n")
dds <- DESeq(dds)

cat("✅ Análise DESeq2 concluída! / DESeq2 analysis completed!\n\n")

# ------------------------------------------------------------------------------
# 7. ANÁLISE EXPLORATÓRIA (PCA)
# 7. EXPLORATORY ANALYSIS (PCA)
# ------------------------------------------------------------------------------
# PCA ajuda a visualizar similaridades entre amostras
# PCA helps visualize similarities between samples

cat("Gerando plot PCA para verificação de qualidade... / Generating PCA plot for quality check...\n")
tryCatch({
  vsd <- vst(dds, blind = FALSE)
  
  if ("condition" %in% colnames(colData(dds))) {
    pca_plot <- plotPCA(vsd, intgroup = "condition")
  } else if ("tissue" %in% colnames(colData(dds))) {
    pca_plot <- plotPCA(vsd, intgroup = "tissue")
  } else {
    pca_plot <- plotPCA(vsd, intgroup = 1)  # Usar primeira coluna
  }
  
  # Mostrar o plot
  # Show plot
  print(pca_plot)
  
  cat("✅ PCA gerado. Examine o gráfico para: / PCA generated. Examine plot for:\n")
  cat("   1. Agrupamento de réplicas técnicas / Technical replicate clustering\n")
  cat("   2. Separação entre grupos experimentais / Separation between experimental groups\n")
  cat("   3. Identificação de outliers / Outlier identification\n\n")
}, error = function(e) {
  cat("⚠️  Erro ao gerar PCA:", e$message, "\n")
  cat("Continuando com análise... / Continuing with analysis...\n")
})

# ------------------------------------------------------------------------------
# 8. EXPORTAÇÃO DOS RESULTADOS
# 8. RESULTS EXPORT
# ------------------------------------------------------------------------------

# Função para exportar dados de forma organizada
# Function to export data in organized way
export_txi_data <- function(txi, metadata = NULL, base_filename = "salmon_results") {
  cat("Exportando dados... / Exporting data...\n")
  
  # 1. Contagens brutas (usadas no DESeq2)
  # 1. Raw counts (used in DESeq2)
  counts_df <- as.data.frame(txi$counts)
  counts_df$gene_id <- rownames(txi$counts)
  counts_df <- counts_df[, c("gene_id", colnames(txi$counts))]
  write.csv(counts_df, 
            file = paste0(base_filename, "_counts.csv"), 
            row.names = FALSE)
  
  # 2. Valores TPM (normalizados para comparação entre genes)
  # 2. TPM values (normalized for between-gene comparison)
  if ("abundance" %in% names(txi)) {
    tpm_df <- as.data.frame(txi$abundance)
    tpm_df$gene_id <- rownames(txi$abundance)
    tpm_df <- tpm_df[, c("gene_id", colnames(txi$abundance))]
    write.csv(tpm_df, 
              file = paste0(base_filename, "_tpm.csv"), 
              row.names = FALSE)
  }
  
  # 3. Comprimentos dos genes
  # 3. Gene lengths
  if ("length" %in% names(txi)) {
    length_df <- as.data.frame(txi$length)
    length_df$gene_id <- rownames(txi$length)
    length_df <- length_df[, c("gene_id", colnames(txi$length))]
    write.csv(length_df, 
              file = paste0(base_filename, "_lengths.csv"), 
              row.names = FALSE)
  }
  
  # 4. Metadados
  # 4. Metadata
  if (!is.null(metadata)) {
    write.csv(metadata, 
              file = paste0(base_filename, "_metadata.csv"))
  }
  
  cat("✅ Exportação concluída! / Export completed!\n")
  cat("📊 Arquivos gerados: / Files generated:\n")
  cat("   - ", paste0(base_filename, "_counts.csv"), " (Contagens brutas / Raw counts)\n")
  if ("abundance" %in% names(txi)) {
    cat("   - ", paste0(base_filename, "_tpm.csv"), " (Valores TPM / TPM values)\n")
  }
  if ("length" %in% names(txi)) {
    cat("   - ", paste0(base_filename, "_lengths.csv"), " (Comprimentos dos genes / Gene lengths)\n")
  }
  if (!is.null(metadata)) {
    cat("   - ", paste0(base_filename, "_metadata.csv"), " (Metadados / Metadata)\n")
  }
}

# Exportar dados
# Export data
export_txi_data(txi, metadata, "GSE299500_analysis")

# Exportar resultados do DESeq2 se houver múltiplos grupos
# Export DESeq2 results if there are multiple groups
if (length(levels(metadata$condition)) >= 2) {
  cat("\nExportando resultados de expressão diferencial...\n")
  cat("Exporting differential expression results...\n")
  
  # Listar todos os contrastes possíveis
  # List all possible contrasts
  conditions <- levels(metadata$condition)
  
  for (i in 1:(length(conditions)-1)) {
    for (j in (i+1):length(conditions)) {
      tryCatch({
        res <- results(dds, contrast = c("condition", conditions[j], conditions[i]))
        res_df <- as.data.frame(res)
        res_df$gene_id <- rownames(res_df)
        
        filename <- paste0("GSE299500_", conditions[j], "_vs_", conditions[i], "_results.csv")
        write.csv(res_df, file = filename, row.names = FALSE)
        cat("✅ ", filename, "\n")
      }, error = function(e) {
        cat("⚠️  Não foi possível calcular contraste", conditions[j], "vs", conditions[i], ":", e$message, "\n")
      })
    }
  }
}

# ------------------------------------------------------------------------------
# 9. VERIFICAÇÃO FINAL
# 9. FINAL VERIFICATION
# ------------------------------------------------------------------------------

check_exported_files <- function(base_filename) {
  cat("\nVerificando arquivos exportados... / Checking exported files...\n")
  
  files <- c(
    paste0(base_filename, "_counts.csv"),
    paste0(base_filename, "_tpm.csv"),
    paste0(base_filename, "_lengths.csv"),
    paste0(base_filename, "_metadata.csv")
  )
  
  for (file in files) {
    if (file.exists(file)) {
      file_info <- file.info(file)
      cat(sprintf("✅ %s - %.2f KB\n", 
                  basename(file), 
                  file_info$size / 1024))
    } else {
      cat(sprintf("⚠️  %s - Não encontrado (pode ser normal) / Not found (may be normal)\n", basename(file)))
    }
  }
}

# Verificar arquivos
# Check files
check_exported_files("GSE299500_analysis")

# ------------------------------------------------------------------------------
# 10. PRÓXIMOS PASSOS SUGERIDOS
# 10. SUGGESTED NEXT STEPS
# ------------------------------------------------------------------------------
cat("\n" + strrep("=", 70) + "\n")
cat("ANÁLISE CONCLUÍDA COM SUCESSO! / ANALYSIS SUCCESSFULLY COMPLETED!\n")
cat(strrep("=", 70) + "\n\n")

cat("Próximos passos recomendados para GSE299500: / Recommended next steps for GSE299500:\n")
cat("1. Examinar os metadados em detalhe para definir corretamente os grupos:\n")
cat("   View(pdata)\n\n")
cat("2. Extrair resultados de expressão diferencial para múltiplos contrastes:\n")
cat("   # uIRI vs Sham (efeito da lesão)\n")
cat("   res_uirí_vs_sham <- results(dds, contrast = c('condition', 'uIRI', 'Sham'))\n")
cat("   # uIRI + MSC vs uIRI (efeito do tratamento)\n")
cat("   res_uirí_msc_vs_uirí <- results(dds, contrast = c('condition', 'uIRI_MSC', 'uIRI'))\n")
cat("   # uIRI + MSC vs Sham (efeito combinado)\n")
cat("   res_uirí_msc_vs_sham <- results(dds, contrast = c('condition', 'uIRI_MSC', 'Sham'))\n\n")
cat("3. Filtrar genes significativos (padj < 0.05):\n")
cat("   sig_genes <- subset(res_uirí_vs_sham, padj < 0.05)\n\n")
cat("4. Análise de enriquecimento de vias para Mus musculus:\n")
cat("   Instalar: BiocManager::install('org.Mm.eg.db')\n")
cat("   enrichGO(gene = rownames(sig_genes), OrgDb = org.Mm.eg.db)\n\n")
cat("5. Análise de caminhos usando KEGG:\n")
cat("   enrichKEGG(gene = rownames(sig_genes), organism = 'mmu')\n\n")

cat("Interpretação dos resultados: / Results interpretation:\n")
cat("- Genes UP em uIRI vs Sham: Resposta à lesão por I/R\n")
cat("- Genes DOWN em uIRI vs Sham: Genes reprimidos pela lesão\n")
cat("- Genes UP em uIRI_MSC vs uIRI: Resposta ao tratamento com MSC\n")
cat("- Genes DOWN em uIRI_MSC vs uIRI: Genes normalizados pelo tratamento\n\n")

cat("Recursos úteis específicos para Mus musculus: / Useful resources specific for Mus musculus:\n")
cat("- Ensembl Mouse: https://www.ensembl.org/Mus_musculus/Info/Index\n")
cat("- KEGG Mouse: https://www.genome.jp/kegg-bin/show_organism?org=mmu\n")
cat("- MGI (Mouse Genome Informatics): http://www.informatics.jax.org/\n")
cat("- Tutorial DESeq2: https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html\n")
cat("- GEO: https://www.ncbi.nlm.nih.gov/geo/\n")

cat("\nAjustes necessários pelo usuário: / Required user adjustments:\n")
cat("1. Caminhos dos arquivos (linhas 87, 159)\n")
cat("2. Verificar se os padrões identificam corretamente os TRÊS grupos:\n")
cat("   - Sham: 'sham|control|ctrl'\n")
cat("   - uIRI: 'uirí|uirí|uirí|ischemia|reperfusion|iri|injury|lesion' (sem MSC)\n")
cat("   - uIRI + MSC: 'msc|mesenchymal|stem' (contém uIRI + MSC)\n")
cat("3. Nomes de amostras se não corresponderem automaticamente\n")

# ------------------------------------------------------------------------------
# FIM DO SCRIPT / END OF SCRIPT
# ------------------------------------------------------------------------------