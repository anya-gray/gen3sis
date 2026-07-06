# Copyright (c) 2020, ETH Zurich


#' Allows defining the function that changes the values of traits of a given
#' species at each time-step and in each site. If no operations are provided, traits are not changing
#'
#' @details This function is called for any single species alongside an index for
#' the geographical clusters within the species
#'
#' @param species the target species object whose traits will be changed
#' @param cluster_indices an index vector indicating the cluster every occupied site is part of
#' @param landscape the current landscape which can co-determine the rate of trait changes
#' @param config the current config
#'
#' @return the mutated species traits matrix
#' @export
apply_evolution <- function(species, cluster_indices, landscape, config){
  stop("this function documents the user function interface only, do not use it")
}


loop_evolution <- function(config, data, vars){
  if(config$gen3sis$general$verbose>=3){
    cat(paste("entering mutation module \n"))
  }

  data$all_species <- lapply(data$all_species, evolve, data$landscape, data$distance, config)

  if(config$gen3sis$general$verbose>=3){
    cat(paste("exiting mutation module \n"))
  }
  return(list(config = config, data = data, vars = vars))
}


evolve <- function(species, landscape, distance_matrix, config){
  if (!length(species[["abundance"]])) {
    return(species)
  }
  species_presence <- names(species[["abundance"]])
  # cat(species_presence)
  # store length here to stop recalculating
  len_sp <- length(species_presence)
  distances <- config$gen3sis$dispersal$get_dispersal_values(len_sp, species, landscape, config)

  permutation <- sample(1:len_sp, len_sp)
  
  # 22/05/26 edits: add timer to slow function
  startTime <- Sys.time()
  cat("\nevolution.R:\nlength(species_presence) == ", len_sp, "\n")

  # if(len_sp<2000){
      # cluster_indices <- Tdbscan_variable(distance_matrix[species_presence[permutation],species_presence[permutation],
      #                                                    drop=FALSE], distances, 1)
  # }else{
      cluster_indices <- Tdbscan_variable_parallel(distance_matrix[species_presence[permutation],species_presence[permutation],
                                                         drop=FALSE], distances, 1)
  # }
    

  endTime <- Sys.time()
  elapsed <- as.numeric(endTime - startTime, units = "secs")
  cat("Time in & out of C: ", elapsed, " secs\n") 
  
  
  
  cluster_indices <- cluster_indices[order(permutation)]

  new_traits <- config$gen3sis$mutation$apply_evolution(species, cluster_indices, landscape, config)

  species_traits <- colnames(species[["traits"]])
  species[["traits"]][ , species_traits] <- new_traits[, species_traits, drop=FALSE]

  return(species)
}



#' No evolution considered
#'
#' @param species the current species
#' @param cluster_indices indices to assign cells to geographic clusters
#' @param landscape the current landscape
#' @param config the general config
#' @return returns an invisible empty species traits when no evolution is considered
#'
#' @export
evolution_mode_none <- function(species, cluster_indices, landscape, config){
  return(invisible(species[["traits"]]))
}

