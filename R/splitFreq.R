#' Split Frequencies
#' 
#' Calculate the split frequencies and difference in split frequencies between runs or between windows of the same run
#' 
#' @param runs A list of rwty.chain type
#' @param windows A boolean to set if the calculation is within runs or between runs
#' 
#' @return A list with name of the split, its frequency and the difference in frequency for the comparison in place
#' 
#' @export

splitFreq <- function(runs, windows = FALSE) {
  .split_freq_cached(runs, windows, .new_topology_cache())
}

.split_freq_cached <- function(runs, windows = FALSE, cache) {
  named_freq <- function(x, start, end) .clade_named_cached(x, start, end, cache)
  original <- function(runs, windows) .splitFreq_original(runs, windows, named_freq)
  get_info <- getInfo
  nr <- length(runs)

  # Com uma corrida e windows=FALSE, preservar o caminho antigo literalmente.
  if (!isTRUE(windows) && nr < 2L) return(original(runs, windows = FALSE))
  if (nr < 1L) return(original(runs, windows = windows))

  # O algoritmo original permite matches multiplos quando ha nomes duplicados.
  # Nesse caso, a correspondencia um-a-um nao seria equivalente.
  fast_pair <- function(names1, freq1, names2, freq2) {
    if (!is.character(names1) || !is.character(names2) ||
        length(freq1) != length(names1) || length(freq2) != length(names2) ||
        anyNA(names1) || anyNA(names2) ||
        anyDuplicated(names1) || anyDuplicated(names2)) {
      return(NULL)
    }
    pos2 <- match(names1, names2)
    pos1 <- which(!is.na(pos2))
    if (!length(pos1)) return(NULL) # preservar casos-limite no codigo original
    pos2 <- pos2[pos1]
    # Preserva a ordem do duplo loop original: primeiro indice da run 1.
    dif <- abs(freq1[pos1] - freq2[pos2])
    avg <- (freq1[pos1] + freq2[pos2]) / 2
    names(dif) <- names1[pos1]
    names(avg) <- names1[pos1]
    list(dif = dif, avg = avg)
  }

  listDiffSplits <- list()
  listFrequencies <- list()
  count <- 0L

  if (!isTRUE(windows)) {
    all_df <- lapply(seq_len(nr), function(i) {
      x <- get_info(runs, i, trees = TRUE)
      named_freq(x, start = 1, end = length(x))
    })
    # O original possui tratamento especial para conjuntos vazios;
    # reproduzimos fielmente recorrendo a ele quando ha dados vazios.
    if (any(vapply(all_df, nrow, integer(1L)) == 0L)) {
      return(original(runs, windows = FALSE))
    }
    for (r1 in seq_len(nr - 1L)) {
      for (r2 in seq.int(r1 + 1L, nr)) {
        a <- all_df[[r1]]
        b <- all_df[[r2]]
        both <- fast_pair(a$cladenames_post, a$cladefreqs_post,
                          b$cladenames_post, b$cladefreqs_post)
        if (is.null(both)) return(original(runs, windows = FALSE))
        count <- count + 1L
        listDiffSplits[[count]] <- both$dif
        listFrequencies[[count]] <- both$avg
      }
    }
  } else {
    for (i in seq_len(nr)) {
      x <- get_info(runs, i, trees = TRUE, splitWindows = TRUE)
      if (length(x) != 2L) return(original(runs, windows = TRUE))
      a <- named_freq(x[[1L]], start = 1, end = length(x[[1L]]))
      b <- named_freq(x[[2L]], start = 1, end = length(x[[2L]]))
      if (length(a[[1L]]) == 0L || length(b[[1L]]) == 0L) {
        return(original(runs, windows = TRUE))
      }
      both <- fast_pair(a$cladenames, a$cladefreqs,
                        b$cladenames, b$cladefreqs)
      if (is.null(both)) return(original(runs, windows = TRUE))
      count <- count + 1L
      listDiffSplits[[count]] <- both$dif
      listFrequencies[[count]] <- both$avg
    }
  }
  # Contrato do Convenience: matriz 2 x N cujas celulas sao listas.
  # Nao retornar list(listDiffSplits, listFrequencies): isso muda o tipo
  # e quebra o formato esperado pelo checkConvergence().
  rbind(listDiffSplits, listFrequencies)
}


# Original fallback for edge cases.
.splitFreq_original <- function(runs, windows=FALSE, named_freq=clade.freq.named){
  
  if(!windows){
    
    all_df <- vector("list", length = 0)
    
    for (i in 1:length(runs)){
      
      x <- getInfo(runs, i, trees = TRUE)
      cladefreqs <- named_freq(x, start = 1, end = length(x))
      all_df[[i]] <- cladefreqs
    }
    
    listDiffSplits <- list()
    listFrequencies <- list()
    count <- 0
    
    check_null <- T
    for (i in 1:length(runs)) {
      if( nrow(all_df[[i]]) == 0 ){
        check_null <- F
      }
    }
    
    if( check_null ){
      if( length(runs) == 1 ){
        
        listDiffSplits <- as.character(all_df[[1]]$cladenames_post)
        
        listFrequencies <- as.numeric(all_df[[1]]$cladefreqs_post)
        
      }else {
        
        for (r1 in 1:(length(all_df)-1)){
          for (r2 in (r1+1):length(all_df)) {
            
            vecSplits <- vector()
            vecNames <- vector()
            vecFreqs <- vector()
            
            for (z in 1:length(all_df[[r1]]$cladenames_post)){
              
              for (j in 1:length(all_df[[r2]]$cladenames_post)){
                
                if( as.character(all_df[[r1]]$cladenames_post[z]) == as.character(all_df[[r2]]$cladenames_post[j]) ){
                  
                  exp_diff <- 0
                  
                  vecSplits <- c ( vecSplits, ( abs (all_df[[r1]]$cladefreqs_post[z] - all_df[[r2]]$cladefreqs_post[j] ) ) )
                  
                  vecNames <- c( vecNames, as.character(all_df[[r1]]$cladenames_post[z]) )
                  
                  vecFreqs <- c( vecFreqs, ((all_df[[r1]]$cladefreqs_post[z] + all_df[[r2]]$cladefreqs_post[j])/2))
                }
              }
            }
            
            count <- count+1
            listDiffSplits[[count]] <- vecSplits
            names(listDiffSplits[[count]]) <- vecNames
            listFrequencies[[count]] <- vecFreqs
            names(listFrequencies[[count]]) <- vecNames
          }
          
        }
      }
    }
    
    listAll <- rbind(listDiffSplits,listFrequencies)
  }
  
  else{
    
    listDiffSplits <- list()
    listFrequencies <- list()
    count <- 0
    
    for (i in 1:length(runs)){
      
      vecSplits <- vector()
      vecFreqs <- vector()
      vecNames <- vector()
      
      x <- getInfo(runs, i, trees=TRUE, splitWindows = TRUE)
      
      compar_1 <- named_freq(x[[1]], start = 1, end = length(x[[1]]))
      compar_2 <- named_freq(x[[2]], start = 1, end = length(x[[2]]))
      
      if ( length(compar_1[[1]]) > 0 & length(compar_2[[1]]) > 0 ){
        for (z in 1:length(compar_1[[1]])) {
          for (j in 1:length(compar_2[[1]])) {
            if( as.character(compar_1$cladenames[z]) == as.character(compar_2$cladenames[j]) ){
              
              exp_diff <- 0
              
              vecSplits <- c ( vecSplits, ( abs (compar_1$cladefreqs[z] - compar_2$cladefreqs[j] ) ) )
              
              vecFreqs <- c( vecFreqs, ((compar_1$cladefreqs[z] + compar_2$cladefreqs[j])/2))
              
              vecNames <- c( vecNames, as.character(compar_1$cladenames[z]))
            }
          }
        } 
      }
      
      count <- count+1
      listDiffSplits[[count]] <- vecSplits
      names(listDiffSplits[[count]]) <- vecNames
      listFrequencies[[count]] <- vecFreqs
      names(listFrequencies[[count]]) <- vecNames
      
    }
    listAll <- rbind(listDiffSplits,listFrequencies)
  }
  
  return(listAll)
  
}
