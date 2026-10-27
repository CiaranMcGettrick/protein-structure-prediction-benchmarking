library(tidyr)
library(ggplot2)

protein_results <- read.csv("~/Development/Protein-Folding/protein_results.csv")
fusion_results <- protein_results[grepl("-", protein_results$Protein),]
other_results <- protein_results[!grepl("-", protein_results$Protein),]

pairwise_sim <- function(x, A, B){
  scores <- x$Score[(x$A == A & x$B == B)]
  
  out <- list()
  out$scores <- scores
  out$mean   <- mean(scores, na.rm=TRUE)
  out$median <- median(scores, na.rm=TRUE)
  out$stdev  <- sd(scores, na.rm=TRUE)
  
  return(out)
}

predictors <- c('AlphaFold3','Boltz2','ESMFold','Omegafold')
n_predictors <- length(predictors)
heat_matrix <- matrix(0, nrow=n_predictors, ncol=n_predictors)
rownames(heat_matrix)<-predictors
colnames(heat_matrix)<-predictors

for (i in 1:n_predictors)
{
  for (j in 1:n_predictors)
  {
    A <- predictors[i]
    B <- predictors[j]
    if (A == B)
    { heat_matrix[i,j]<-NA } else {
      val <- pairwise_sim(fusion_results, A, B)
      heat_matrix[i,j]<-val$median
    }
  }
}

heatmap(heat_matrix)

{
  known_plots <- list()
  for (i in 1:n_predictors)
  {
    data <- other_results
    less_data <- data[data$B == predictors[i],]
    less_data$A <- factor(less_data$A, levels=c("AlphaFold3", "Boltz2", "ESMFold", "Omegafold","Truth"))
    if (i == n_predictors){x_label = "Characterized"} else {x_label = NULL}
    p <- ggplot(less_data, aes(x = A, y = Score)) +
      geom_boxplot(fill = "skyblue", alpha = 1) +
      scale_x_discrete(drop=FALSE) +
      ylim(0,1) +
      labs(y = predictors[i], x = x_label, title=NULL) +
      theme_minimal()
    known_plots[[i]]<-p
  }
  
  known_col <- wrap_plots(known_plots, ncol=1, xlab="Characterized") +
    plot_annotation(
      title = "Characterized",
      theme = theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
    )
  
  fusion_plots <- list()
  for (i in 1:n_predictors)
  {
    data <- fusion_results
    less_data <- data[data$B == predictors[i],]
    less_data$A <- factor(less_data$A, levels=c("AlphaFold3", "Boltz2", "ESMFold", "Omegafold","Parent_A","Parent_B"))
    if (i == n_predictors){x_label = "Fusion Proteins"} else {x_label = NULL}
    p <- ggplot(less_data, aes(x = A, y = Score)) +
      geom_boxplot(fill = "orange", alpha = 1) +
      scale_x_discrete(drop=FALSE) +
      ylim(0,1) +
      labs(y = predictors[i], x = x_label, title=NULL) +
      theme_minimal()
    fusion_plots[[i]]<-p
  }
  
  fusion_col <- wrap_plots(fusion_plots, ncol=1) +
    plot_annotation(
      title = "Fusion Proteins",
      theme = theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5))
    )
  
  combined_plots <- (known_col | fusion_col) +
    plot_annotation(
      title = "Predicted Protein Structures: Pairwise Comparisons",
      theme = theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.05),
      )
    )
  print(combined_plots)
}

