############################################################
# 0. Pacotes
############################################################
library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(DESeq2)
library(edgeR)
library(mixOmics)
library(vsn)
library(AnnotationDbi)
library(org.Bt.eg.db)

############################################################
# 1. CARREGAR E LIMPAR FEATURECOUNTS
############################################################
setwd("C:/Users/FMVZ/Documents/Orientados/Nicole/ANALISE FINAL IC/")
# featureCounts raw
fc1 <- read.delim("FeaturesCounts_DP_S34-48.txt", comment.char="#")

# Remover colunas anotativas
annot_cols <- c("Geneid","Chr","Start","End","Strand","Length")

fc<-fc1[,!colnames(fc1)%in%annot_cols]

counts_mrna <- fc

# GeneID vira rownames
rownames(counts_mrna) <- fc1$Geneid

# Nomes das amostras (remover .bam)
    colnames(counts_mrna) <- colnames(counts_mrna) %>% 
     
    str_replace(".fastqAligned.sortedByCoord.out.bam","")
    
    colnames(counts_mrna) <- sub(".*\\.(\\d+)_.*", "\\1", colnames(counts_mrna))
    
    colnames(counts_mrna) <- paste0("sample_", colnames(counts_mrna))
    
    head(counts_mrna)
    
    
    ############################################################
    ensembl_clean <- sub("\\..*", "", rownames(counts_mrna))
    
    ############################################################
    # 2. Mapear ENSEMBL → SYMBOL
    ############################################################
    map <- AnnotationDbi::select(
      org.Bt.eg.db,
      keys    = unique(ensembl_clean),
      keytype = "ENSEMBL",
      columns = c("ENSEMBL", "SYMBOL")
    )
    
    # alinhar na ordem correta
    map_ord <- map[match(ensembl_clean, map$ENSEMBL), ]
    
    symbols <- map_ord$SYMBOL   # pode ter NA aqui
    
    ############################################################
    # 3. Filtrar para manter somente genes com SYMBOL válido
    ############################################################
    keep <- !is.na(symbols)
    
    counts_mrna_filtered <- counts_mrna[keep, ]
    symbols_filtered     <- symbols[keep]
    
    # agora só temos genes com símbolo válido
    length(symbols_filtered)
    
    counts_mrna_gene <- rowsum(counts_mrna_filtered, group = symbols_filtered)
    
    # agora rownames = SYMBOL e todos são únicos
    head(rownames(counts_mrna_gene))
    dim(counts_mrna_gene)
    counts_mrna <- counts_mrna_gene
############################################################
# 2. IMPORTAR E SELECIONAR METABÓLITOS DOS 5 DIAS
############################################################
    
    metab <- read_xlsx("metaboloma_5dias.xlsx")
    
    # primeira coluna = nome do metabólito
    metab <- as.data.frame(metab)
    
    rownames(metab) <- metab$`Lipid name`
    metab <- metab[,-1]
    
    # manter apenas colunas com "5" indicando coleta aos 5 dias
    metab_5 <- metab 

############################################################
# 3. HARMONIZAÇÃO DOS NOMES DAS AMOSTRAS ENTRE BLOCOS
############################################################
    
    # Identificar interseção
    common_samples <- intersect(colnames(counts_mrna), colnames(metab_5))
    
    common_samples
    
    common_samples1 <- common_samples[-7]
    
    counts_mrna <- counts_mrna[, common_samples1]
    
    metab_5     <- metab_5[, common_samples1]

############################################################
# 4. DEFINIR GRUPO (CF × CTRL)
############################################################

    # Exemplo: nomes das amostras contêm "precoce5" = CF, e "convencional5" = Control
    Group <- c(rep("DP",5), rep("DC",4))

############################################################
# 5. NORMALIZAÇÃO mRNA (VST)
############################################################
rm(dge)
    dge <- DGEList(counts = counts_mrna)
   
     keep <- filterByExpr(dge, group=Group)
    
     dge <- dge[keep,,keep.lib.sizes=FALSE]
    
     counts_filt <- dge$counts
    
     coldata <- data.frame(Group)
    
     rownames(coldata) <- colnames(counts_filt)
    
     dds <- DESeqDataSetFromMatrix(countData=counts_filt, colData=coldata, design=~Group)
    
     dds <- estimateSizeFactors(dds)
    
     vst_mrna <- vst(dds, blind=TRUE)
    
     X_mrna <- t(assay(vst_mrna))
    
     png("MeanSDplot_mRNA.png", 10,6, "cm", res=600)
     meanSdPlot(t(X_mrna))
     dev.off()
     
    png("boxplot_mRNA.png", 12,10,"cm",res=600)
    boxplot(t(X_mrna))
    dev.off()  
############################################################
# 6. NORMALIZAÇÃO DO BLOCO METABÓLICO
############################################################

# Imputar NA via mediana do metabólito
metab_5_imp <- apply(metab_5, 1, function(x){
  x[is.na(x)] <- median(x, na.rm=TRUE)
  x
})
metab_5_imp <- t(metab_5_imp)

# log-transformação
metab_log <- vsn::justvsn(metab_5_imp*100000)
meanSdPlot(metab_log)

png("MeanSDplot_Metabolites.png", 10,10, "cm", res=600)
meanSdPlot(metab_log)
dev.off()
X_metab <- t(metab_log)
png("boxplot_Metabolites.png", 12,10, "cm", res=600)
boxplot((metab_log))
dev.off()
############################################################
# 7. Z-SCORE EM CADA BLOCO
############################################################

X_list <- list(
  mRNA = (X_mrna),
  Metabolome = (X_metab)
)




############################################################
# 7.1 CORRELATION AMONG OMICS
############################################################


############################################################

##OBTENCAO DE DEGs

############################################################

library(edgeR)
library(DESeq2)

# Filtragem inteligente baseada no desenho experimental
keep <- filterByExpr(counts_mrna, group = Group)
counts_filtered <- counts_mrna[keep, ]

# Criar DESeqDataSet
coldata <- data.frame(Group = Group)
rownames(coldata) <- colnames(counts_filtered)

dds <- DESeqDataSetFromMatrix(
  countData = counts_filtered,
  colData   = coldata,
  design    = ~ Group
)

# Estima tamanhos de biblioteca + dispersão + modelo NB
dds <- DESeq(dds)
dds
# Extração de DEGs com shrink de logFC
library(apeglm)
res <- results(dds, contrast = c("Group", "DP", "DC"))
res_shrink <- lfcShrink(dds, coef="Group_DP_vs_DC", type="apeglm")

# Filtrar genes DE significativos
sig <- res_shrink$pvalue < 0.05 & abs(res_shrink$log2FoldChange) > 0.5
deg_genes <- rownames(res_shrink)[sig]


# Matriz final só com DEGs
counts_mrna_gene_sig <- counts_filtered[deg_genes, ]
dim(counts_mrna_gene_sig)

###
            
            ############################################################
            # VOLCANO PLOT COM ggrepel — DESTACANDO GENES UP/DOWN
            ############################################################
            
            library(ggplot2)
            library(ggrepel)
            
            # 1. Preparar tabela base
            volc <- as.data.frame(res_shrink)
            volc$gene <- rownames(volc)
            
            # 2. Criar -log10(p-value)
            volc$neglogp <- -log10(volc$pvalue)
            
            # 3. Classificação UP / DOWN / NS
            volc$Status <- "NS"  # não significativo
            
            volc$Status[volc$log2FoldChange >  0.5 & volc$pvalue < 0.05] <- "UP"
            volc$Status[volc$log2FoldChange < -0.5 & volc$pvalue < 0.05] <- "DOWN"
            
            # 4. Filtrar somente genes significativos para texto
            volc_sig <- subset(volc, Status != "NS")
            volc_sig$genes <- rownames(volc_sig) 
            writexl::write_xlsx(volc_sig,"resultadosNovos_DESeq2.xlsx", col_names = TRUE)
            nrow(volc_sig)
            nrow(volc_sig[volc_sig$Status=="UP",])
            nrow(volc_sig[volc_sig$Status=="DOWN",])
            nsig <- data.frame(total=nrow(volc_sig), Up_reg=   nrow(volc_sig[volc_sig$Status=="UP",]), Down_reg=  nrow(volc_sig[volc_sig$Status=="DOWN",]))
            writexl::write_xlsx(nsig,"NumeroDeSignificativos.xlsx")
            
            ############################################################
            # 5. Volcano plot com labels (ggrepel)
            ############################################################
            
            p_volcano_labels <- ggplot(volc, aes(x = log2FoldChange, y = neglogp, color = Status)) +
              
              # Pontos
              geom_point(alpha = 0.85, size = 2.2) +
              
              # Cores
              scale_color_manual(
                values = c(
                  "UP"   = "red3",
                  "DOWN" = "royalblue3",
                  "NS"   = "gray70"
                )
              ) +
              
              # Labels para genes significativos
              geom_text_repel(
                data = volc_sig,
                aes(label = gene),
                size = 3.2,
                box.padding = 0.4,
                max.overlaps = 200,
                min.segment.length = 0,
                segment.alpha = 0.6
              ) +
              
              # Linhas de cutoff
              geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
              geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
              
              # Tema
              theme_bw(base_size = 14) +
              
              labs(
                title = "Volcano Plot — Genes Regulados (DP vs DC)",
                x = "log2 Fold Change",
                y = "-log10(p-value)",
                color = "Status"
              )
            
            # Mostrar o gráfico
            png("VolcanoPlot_mRNA.png", 18,12, "cm", res=600)
            
            print(p_volcano_labels)
            dev.off()
            ############################################################
            # FIM DO BLOCO
            ############################################################





###########################################################

# sPLS

###########################################################
            
           X_list <- list(
              mRNA       = t(counts_mrna_gene_sig),
              Metabolome = X_metab
            )
      
            # for square matrix filled with 0.1s
            design = matrix(0.5, ncol = length(X_list), nrow = length(X_list), 
                            dimnames = list(names(X_list), names(X_list)))
            diag(design) = 0 # set diagonal to 0s
            
            design

list.keepX = c(10, 10) # select arbitrary values of features to keep
list.keepY = c(10, 10)

# generate three pairwise PLS models
pls1.tst <- spls(X_list[["mRNA"]], X_list[["Metabolome"]], 
             keepX = list.keepX, keepY = list.keepY, scale = T) 
# plot features of first PLS
plotVar(pls1.tst, cutoff = 0.5, title = "(a) miRNA vs mRNA", 
        legend = c("miRNA", "mRNA"), 
        var.names = T, style = 'graphics', 
        pch = c(16, 17), cex = c(1,1), 
        col = c('darkorchid', 'orange'))

# calculate correlation of miRNA and mRNA
cor(pls1.tst$variates$X, pls1.tst$variates$Y) 


        ###otimizacao
        #N de Componentes
        pls1 <- spls(X_list[["mRNA"]], X_list[["Metabolome"]], 
                     scale = T, mode = "regression", ncomp = 8) 
        # repeated CV tuning of component count
        perf.spls.liver <- perf(pls1,
                                validation = 'Mfold',
                               folds = 3,
                                nrepeat = 100
                               ) 
        png("perfNCompOptimization.png", 15,10, "cm", res=600)
        plot(perf.spls.liver, criterion = 'Q2.total')
        dev.off()
        
        #N variaveis por componetes - DEG Permanecem todas
        # set range of test values for number of variables to use from X dataframe
        list.keepX <- c(seq(12,30,3))# c(seq(20, 50, 5))
        # set range of test values for number of variables to use from Y dataframe
        list.keepY <- c(seq(6,30,3)) 
        
        tune.spls.liver <- tune.spls(X_list[["mRNA"]], X_list[["Metabolome"]], ncomp = 2,
                                     test.keepX = list.keepX, scale = T, 
                                     test.keepY = list.keepY,
                                     nrepeat = 500, folds = 3, # use 10 folds
                                     mode = 'regression', 
                                     measure = 'cor', 
                                     progressBar = T) 
        
        png("Tune_Varible_per_NComp_lasso_Optimization.png", 15,15, "cm", res=600)
        plot(tune.spls.liver)         # use the correlation measure for tuning
        dev.off()
        
        # Q2 TOTAL (numérico)
        Q2_total <- perf.spls.liver$measures$Q2.total
        Q2_total
        q2_c1 <- subset(perf.spls.liver$measures$Q2.total$values, comp == 1)$value
        q2_c2 <- subset(perf.spls.liver$measures$Q2.total$values, comp == 2)$value
        
        hist(q2_c1, main="Q² distribution (comp 1)", xlab="Q²", col="grey80", border="grey40")
        hist(q2_c2, main="Q² distribution (comp 2)", xlab="Q²", col="grey80", border="grey40")
        
        
        ###
        tune.spls.liver$choice.keepX
        tune.spls.liver$choice.keepY
        # extract optimal number of variables for X dataframe
        optimal.keepX <- tune.spls.liver$choice.keepX 
        
        # extract optimal number of variables for Y datafram
        optimal.keepY <- tune.spls.liver$choice.keepY
        
        optimal.ncomp <-  length(optimal.keepX) # extract optimal number of components
          
        # use all tuned values from above
        final.spls.liver <- spls(X_list[["mRNA"]], X_list[["Metabolome"]], ncomp = optimal.ncomp, 
                                 keepX = optimal.keepX,
                                 keepY = optimal.keepY,
                                 mode = "regression") # explanitory approach being used, 
        # hence use regression mode
        
        plotIndiv(final.spls.liver, ind.names = FALSE, 
                  rep.space = "X-variate", # plot in X-variate subspace
                  group = Group, # colour by time group
                  pch = as.factor(Group), 
                  col = color.mixo(1:2), 
                  legend = TRUE, legend.title = 'Time', legend.title.pch = 'Dose')
        
        plotIndiv(final.spls.liver, ind.names = FALSE,
                  rep.space = "Y-variate", # plot in Y-variate subspace
                  group = Group, # colour by time group
                  pch = as.factor(Group), 
                  col= color.mixo(1:2), 
                  legend = TRUE, legend.title = 'Time', legend.title.pch = 'Dose')
        
        png("IndividualsPlot.png", 10,10, "cm", res=600)  
        plotIndiv(final.spls.liver, ind.names = FALSE, 
                  rep.space = "XY-variate", # plot in averaged subspace
                  group = Group, # colour by time group
                  pch = as.factor(Group), 
                  col= color.mixo(1:2), 
                  legend = TRUE, legend.title = 'Time', legend.title.pch = 'Dose')
        dev.off()
        
        png("CorncordandArrowPlot.png", 10,10, "cm", res=600)
        plotArrow(final.spls.liver, ind.names = FALSE,
                  group = Group, # colour by time group
                  col = color.mixo(1:2),
                  legend.title = 'Group')
        dev.off()
        
        # form new perf() object which utilises the final model
        perf.spls.liver <- perf(final.spls.liver, 
                                folds = 5, nrepeat = 10, # use repeated cross-validation
                                validation = "Mfold", 
                                dist = "max.dist",  # use max.dist measure
                                progressBar = FALSE)
        
        # plot the stability of each feature for the first two components, 
        # 'h' type refers to histogram
        png("VariableStability.png", 20,10, "cm", res=600)
        par(mfrow=c(1,2)) 
        plot(perf.spls.liver$features$stability.X[[1]], type = 'h',
             ylab = 'Stability',
             xlab = 'Features',
             main = '(a) Comp 1', las =2,
             xlim = c(0, 150))
        plot(perf.spls.liver$features$stability.X$comp2, type = 'h',
             ylab = 'Stability',
             xlab = 'Features',
             main = '(b) Comp 2', las =2,
             xlim = c(0, 300))
        dev.off()
        
        png("VariablePlotCorrCartsioan.png", 15,15, "cm", res=600)
        plotVar(final.spls.liver, cex = c(3,4), var.names = c(TRUE, TRUE))
        dev.off()
        
        color.edge <- color.GreenRed(50)  # set the colours of the connecting lines
        
        # X11() # To open a new window for Rstudio
        network(final.spls.liver, comp = 1:2,
                cutoff = 0.7, # only show connections with a correlation above 0.7
                shape.node = c("rectangle", "circle"),block.var.names = T,
                color.node = c("cyan", "pink"),
                color.edge = color.edge,
                save = 'png', # save as a png to the current working directory
                name.save = 'sPLS Liver Toxicity Case Study Network Plot')
        
        cim(final.spls.liver, 
            comp = 1:2,
            xlab = "DEGs selected by lasso sPLS optimazation", 
            ylab = "Metabolites", 
            transpose = T, cutoff = 0.7)

              #####                               
                      # ============================================================
                      # CIM (mixOmics) + customização avançada (ComplexHeatmap)
                      # - Sidebar de logFC (genes)
                      # - Aumentar tamanho dos nomes
                      # - Nomes dos genes em 45 graus
                      # - Separar heatmap por clusters (grid/painéis)
                      # ============================================================
                      
                      # ----------------------------
                      # 0) Pacotes
                      # ----------------------------
                      suppressPackageStartupMessages({
                        library(mixOmics)
                        library(ComplexHeatmap)
                        library(circlize)
                        library(grid)
                      })
                      
                      # ----------------------------
                      # 1) INPUTS que você precisa ter
                      # ----------------------------
                      # final.spls.liver  : objeto do mixOmics (sPLS)
                      # deg_table         : data.frame com pelo menos:
                      #   - deg_table$gene  (mesmo ID/nome usado no bloco X do sPLS / colunas do CIM)
                      #   - deg_table$logFC (log2FC do contraste DP vs DC, por exemplo)
                      #
                      # exemplo para o bloco de genes (ex: "transcriptomics" ou "X")
                      genes_comp1 <- rownames(final.spls.liver$loadings$X)[final.spls.liver$loadings$X[,1] != 0]
                      length(genes_comp1)
                      genes_comp2 <- rownames(final.spls.liver$loadings$X)[final.spls.liver$loadings$X[,2] != 0]
                      length(genes_comp2)
                      genes_selected <- unique(c(genes_comp1, genes_comp2))
                      length(genes_selected)
                      res_log <- data.frame(gene=rownames(res), logFC=res_shrink$log2FoldChange)
                      deg_sig <- res_log[res_log$gene %in% deg_genes,]
                      deg_table <- deg_sig[deg_sig$gene %in% genes_selected,]
                      # OBS: se seu deg_table tiver SYMBOL e o modelo tiver ENSEMBL, ajuste a coluna "gene"
                      # para bater 1:1 com os nomes do objeto final.spls.liver.
                      
                      stopifnot(exists("final.spls.liver"))
                      stopifnot(exists("deg_table"))
                      stopifnot(all(c("gene","logFC") %in% colnames(deg_table)))
                      
                      # ----------------------------
                      # 2) Gerar CIM para obter a matriz (correlações) já organizada
                      # ----------------------------
                      # Aqui o cim() serve para gerar a matriz usada no heatmap (e a ordem dos nomes).
                      res_cim <- cim(
                        final.spls.liver,
                        comp      = 1:2,
                        transpose = TRUE,     # genes no eixo X (colunas), metabólitos no Y (linhas)
                        cutoff    = 0.7,
                        xlab      = "DEGs selected by lasso sPLS optimization",
                        ylab      = "Metabolites selected by lasso sPLS optimization"
                      )
                      
                      # Matriz de correlação usada no CIM (metabólitos x genes)
                      mat_cor   <- res_cim$mat.cor
                      mets_ord  <- res_cim$col.names
                      genes_ord  <- res_cim$row.names
                      
                      # Garantir ordem
                      mat_cor <- t(mat_cor[genes_ord, mets_ord,  drop = FALSE])
                      
                      # ----------------------------
                      # 3) Sidebar (annotation) com logFC dos genes na MESMA ordem do heatmap
                      # ----------------------------
                      lfc <- deg_table$logFC
                      names(lfc) <- deg_table$gene
                      
                      # Reordenar e checar ausentes
                      lfc_ord <- lfc[genes_ord]
                      if (any(is.na(lfc_ord))) {
                        warning(
                          "Alguns genes do CIM não foram encontrados em deg_table (logFC = NA). ",
                          "Verifique se os IDs/nomenclatura batem (SYMBOL vs ENSEMBL etc.)."
                        )
                      }
                      
                      # Paleta contínua para logFC
                      lfc_min <- min(lfc_ord, na.rm = TRUE)
                      lfc_max <- max(lfc_ord, na.rm = TRUE)
                      # garantir que annotation tem o MESMO tamanho e ordem das colunas do mat_cor
                      lfc <- setNames(deg_table$logFC, deg_table$gene)
                      lfc_ord <- lfc[colnames(mat_cor)]   # <-- aqui é o pulo do gato
                      
                      # se ainda houver NAs (genes não encontrados), opcionalmente preencher com 0
                      # lfc_ord[is.na(lfc_ord)] <- 0
                      
                      ha_top <- HeatmapAnnotation(
                        logFC = lfc_ord,
                        col = list(
                          logFC = colorRamp2(
                            c(min(lfc_ord, na.rm = TRUE), 0, max(lfc_ord, na.rm = TRUE)),
                            c("green4", "yellow", "darkorchid")
                          )
                        ),
                        annotation_name_side = "left",
                        annotation_name_gp   = gpar(fontsize = 10)
                      )
                      
                      library(ComplexHeatmap)
                      library(circlize)
                      library(grid)
                      
                      # Paleta bonita e simétrica para correlação
                      col_fun_corr <- colorRamp2(c(-1, 0, 1), c("#2C7BB6", "#F7F7F7", "#D7191C"))
                      
                      ht <- Heatmap(
                        mat_cor,
                        name            = "corr",
                        col             = col_fun_corr,
                        top_annotation  = ha_top,
                        
                        #cluster_rows    = as.dendrogram(hc_col),
                        #cluster_columns = as.dendrogram(hc_row),
                        #row_split       = k_row,
                        #column_split    = k_col,
                        
                        # --- “grid” sutil e gaps entre clusters (fica bem legível)
                        rect_gp         = gpar(col = "grey92", lwd = 0.6),
                        row_gap         = unit(2.5, "mm"),
                        column_gap      = unit(2.5, "mm"),
                        
                        # --- fontes e labels
                        column_names_rot  = 45,
                        column_names_side = "bottom",
                        row_names_side    = "right",
                        column_names_gp   = gpar(fontsize = 10),
                        row_names_gp      = gpar(fontsize = 10),
                        
                        # --- dendrogramas mais “clean”
                        show_row_dend      = TRUE,
                        show_column_dend   = TRUE,
                        row_dend_width     = unit(18, "mm"),
                        column_dend_height = unit(18, "mm"),
                        
                        # --- títulos (opcional, mas deixa com cara de figura)
                        column_title = "DEGs selected by lasso optimization",
                        row_title    = "Metabolites selected by lasso optimization",
                        column_title_gp = gpar(fontsize = 12, fontface = "bold"),
                        row_title_gp    = gpar(fontsize = 12, fontface = "bold"),
                        
                        # --- legenda mais bonita
                        heatmap_legend_param = list(
                          title = "Correlation",
                          at = c(-1, -0.5, 0, 0.5, 1),
                          direction = "horizontal",
                          title_gp  = gpar(fontsize = 10, fontface = "bold"),
                          labels_gp = gpar(fontsize = 9)
                        )
                      )
                      png("CIM_sPLS_HeatmapCorrelation.png", 20,20, "cm", res=600)
                      draw(
                        ht,
                        heatmap_legend_side = "bottom",
                        annotation_legend_side = "left",
                        padding = unit(c(6, 6, 6, 6), "mm")
                      )
                      
                      dev.off()
                      #----------------
                      # 6) (Opcional) Exportar PNG 300 dpi para artigo
                      # ----------------------------
                      # png("CIM_custom_ComplexHeatmap.png", width = 2400, height = 1800, res = 300)
                      # draw(ht)
                      # dev.off()
                      
                      # ----------------------------
                      # 7) (Opcional) Se você AINDA quiser o cim() original com sidebar simples (sem 45°)
                      # ----------------------------
                      # Sidebar de logFC no cim() (col.sideColors) - sem rotação 45°
                      # library(scales)
                       pal_lfc <- colorRampPalette(c("blue","white","red"))(100)
                       lfc_scaled <- scales::rescale(lfc_ord, to = c(1, 100))
                       lfc_cols <- pal_lfc[round(lfc_scaled)]
                      #
                       cim(
                         final.spls.liver,
                         comp      = 1:2,
                         transpose = TRUE,
                         cutoff    = 0.7,
                         row.sideColors  = lfc_cols, 
                         row.cex   = 1.0,
                         col.cex   = 1.0,
                         margins   = c(12, 12),
                         xlab      = "DEGs selected by lasso sPLS optimization",
                         ylab      = "Metabolites"
                       )
                      

###################################################################################################################################

## DIABLO

#####################################################################################################

#####


############################################################
# 8. MB sPLS-DA
############################################################
  

        ############################################################
        # 8.1. Definir número de componentes desejado inicialmente
        ############################################################
        
        ncomp <- 2   # você escolheu testar 2 componentes
        
        ############################################################
        # 8.2. Criar grids de busca para tuning (test.keepX)
        ############################################################
        
        grid_mrna  <- c(seq(5,50,3))
        grid_metab <- c(seq(5,50, 3))
        
        list_keepX <- list(
          mRNA       = grid_mrna,
          Metabolome = grid_metab
        )
        
        
        # for square matrix filled with 0.1s
        design = matrix(0.1, ncol = length(X_list), nrow = length(X_list), 
                        dimnames = list(names(X_list), names(X_list)))
        diag(design) = 0 # set diagonal to 0s
        
        design
        
        ############################################################
        # 8.3. Tuning automático para escolher número ótimo de variáveis
        ############################################################
        set.seed(123)
        
        tune_mb <- tune.block.splsda(
          X = X_list,
          Y = Group,
          scale = T,
          ncomp = ncomp,
          test.keepX = list_keepX,
          design = design,
          validation = "Mfold",
          measure = "BER",
          folds = 3,
          nrepeat = 30,
          dist = "centroids.dist",
          progressBar = TRUE
        )
        
        plot(tune_mb)

        
        ############################################################
        # 8.4. Extrair keepX ótimo encontrado
        ############################################################
       # rm(keepX_opt)
        keepX_opt <- tune_mb$choice.keepX
        print("Valores ótimos de keepX encontrados:")
        print(keepX_opt)
        
        ############################################################
        # 8.5. (Opcional) Determinar número ótimo de componentes
        ############################################################
        
        # ncomp_opt <- getNcomp(tune_mb)
        # print(paste("Número ótimo de componentes:", ncomp_opt))
        
        # Caso queira usar o numero ótimo, substitua ncomp por ncomp_opt no bloco abaixo.
        
        ############################################################
        # 8.6. Ajuste final do modelo MB-sPLS-DA usando keepX ótimo
        ############################################################
        
        mb <- block.splsda(
          X = X_list,
          Y = Group,
          ncomp = ncomp,      # ou ncomp_opt se desejar
          keepX = keepX_opt,
          design = "full",
          scale = TRUE
        )
        
        print("Modelo MB-sPLS-DA ajustado com keepX otimizado.")
        
        
        perf_mb <- perf(
          mb,
          validation = "Mfold",
          folds = 3,
          nrepeat = 10,
          dist = "max.dist",
          progressBar = TRUE
        )
        plot(perf_mb)
        
        perf_mb$MajorityVote.error.rate
        
        auc.splsda = auroc(mb, roc.block = "mRNA", 
                           roc.comp = 2, print = FALSE)
        
        auc.splsda = auroc(mb, roc.block = "Metabolome", 
                           roc.comp = 2, print = FALSE)
        
############################################################
# 9. Avaliação do modelo + Estabilidade das variáveis
############################################################
        get_ber <- function(perf_obj, comp = 1) {
          erc <- perf_obj$error.rate.per.class
          
          if (is.null(erc)) {
            stop("error.rate.per.class não disponível. Veja str(perf_obj$error.rate.per.class).")
          }
          
          # erc deve ser uma lista por bloco: $mRNA, $Metabolome, ...
          blocos <- names(erc)
          
          ber_por_bloco <- sapply(blocos, function(bl) {
            x <- erc[[bl]]
            
            # Em muitas versões, x já é uma matriz: comps x classes
            # Em outras, é lista com $max.dist → matriz
            if (is.list(x)) {
              if (!is.null(x$max.dist)) {
                x <- x$max.dist
              } else {
                stop("Formato inesperado em error.rate.per.class para bloco ", bl)
              }
            }
            
            # linha do componente e média entre classes = BER do bloco
            mean(as.numeric(x[comp, ]), na.rm = TRUE)
          })
          
          # BER global = média do BER entre blocos
          mean(ber_por_bloco, na.rm = TRUE)
        }
        
        
        
############################################################
# 10. TESTE DE PERMUTAÇÃO DO BER
############################################################
        
        ber_obs <- get_ber(perf_mb, comp = ncomp)
        ber_obs
        
        nperm <- 100
        ber_perm <- numeric(nperm)
        
        for (i in seq_len(nperm)) {
          
          Y_perm <- sample(Group)  # embaralha CF/Ctrl
          
          mb_perm <- block.splsda(
            X     = X_list,
            Y     = Y_perm,
            ncomp = ncomp,
            keepX = keepX_opt,
            design = "full",
            scale = TRUE
          )
          
          perf_perm <- perf(
            mb_perm,
            validation = "Mfold",
            folds = 3,
            nrepeat = 20,
            dist = "max.dist",
            progressBar = FALSE
          )
          
          ber_perm[i] <- get_ber(perf_perm, comp = ncomp)
        }
        
        
        p_val <- mean(ber_perm <= ber_obs)
        
        cat("BER observado (comp", ncomp, "):", ber_obs, "\n")
        cat("p-valor (permutações =", nperm, "):", p_val, "\n")
        


############################################################


############################################################
# VISUALIZAÇÕES COMPLETAS DO MIXOMICS PARA MB-sPLS-DA
############################################################

library(mixOmics)
library(ggplot2)

############################################################
# 1. SCORE PLOT (AMOSTRAS)
############################################################

plotIndiv(
  mb,
  comp = c(1,2),
  group = Group,
  ind.names = TRUE,
  legend = TRUE,
  title = "MB-sPLS-DA – Score Plot"
)
        
        plotDiablo(mb, ncomp = 1)     
        plotIndiv(mb, ind.names = FALSE, legend = TRUE, 
                  title = 'DIABLO Sample Plots')

# versão com setas (direção das projeções)
plotArrow(mb, group = Group, title="Projection Arrows")

############################################################
# 2. 3D SCORE PLOT (se houver 3 componentes)
############################################################

# if (mb$ncomp >= 3) {
#   plotIndiv(mb, comp = c(1,2,3), style="3d", group=Group, legend=TRUE)
# }

############################################################
# 3. VARIÁVEIS SELECIONADAS – PLOT VAR
############################################################

plotVar(
  mb,
  comp = c(1,2),cutoff = 0.8,
  legend = TRUE,
  title = "Variáveis Selecionadas (mRNA + Metabólitos)"
)


dev.off()
############################################################
# 4. LOADINGS POR BLOCO
############################################################

# mRNA
plotLoadings(
  mb,
  comp = 1,
  #block = "mRNA",
  contrib = "max",
  method = "mean",
  title = "Loadings – mRNA"
)

plotLoadings(
  mb,
  comp = 2,
  #block = "Metabolome",
  contrib = "max",
  method = "mean",
  title = "Loadings – Metabolômica"
)

############################################################
# 5. CIRCLE PLOT (correlation circle plot)
############################################################

circosPlot(
  mb,
  comp = 1,
  cutoff = 0.9,
  line = TRUE,
  title = "Circos Plot – Correlações mRNA ↔ Metabólitos"
)

############################################################
# 6. CIM – Clustered Image Map (heatmap integrativo)
############################################################

cimDiablo(
  mb,trim = T,transpose = T,
  comp = 1,
  title = "CIM – Heatmap Integrativo"
)

############################################################
# 7. RELEVANCE NETWORK – Rede de correlação integrada
############################################################

network(mb, blocks = c(1,2),
        color.node = c('darkorchid', 'brown1'), cutoff = 0.7)


############################################################
# 10. PAIRWISE BLOCK RELATIONSHIPS
############################################################

plotDiablo(
  mb,
  legend = TRUE,
  title = "DIABLO Pairwise Relationships"
)


############################################################
# 12. BOXPLOTS DAS VARIÁVEIS PRINCIPAIS
############################################################

top_mrna  <- head(selected_mrna, 10)
top_metab <- head(selected_metab, 10)

par(mfrow=c(2,5))
for(g in top_mrna){
  boxplot(X_list$mRNA[,g] ~ Group, main=g, col=c("skyblue","tomato"))
}

par(mfrow=c(2,5))
for(m in top_metab){
  boxplot(X_list$Metabolome[,m] ~ Group, main=m, col=c("skyblue","tomato"))
}

############################################################
# 13. PLOT DE CORRELAÇÃO ENTRE BLOCOS
############################################################

\
############################################################
# FIM DAS VISUALIZAÇÕES COMPLETAS
############################################################
