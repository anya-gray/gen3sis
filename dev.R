#' 
#' 
#' source(dev.R) to load my locally installed version of Gen3sis 
#' 
#' 



pkgbuild::compile_dll(path = "~/kira_array/User_Homes/agray/Documents/Research/Gen3sis_DevLab/gen3sis")
devtools::load_all(path = "~/kira_array/User_Homes/agray/Documents/Research/Gen3sis_DevLab/gen3sis")
