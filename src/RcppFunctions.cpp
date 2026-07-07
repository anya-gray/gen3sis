// Copyright (c) 2020, ETH Zurich

// Author: Oskar Hagen (oskar@hagen.bio) partially adapted from Theo Gaboriau (theo.gaboriau@unil.ch)


// EDITS BEGUN ON 13/04
//  - mainly to make the algorithms clearer

// PERFORMANCE EDITS FROM 29/06

#include <Rcpp.h>
using namespace Rcpp;

#include <iostream>
#include <chrono>
using namespace std;
using namespace std::chrono;

#ifdef _OPENMP
#include <omp.h>
#endif


// [[Rcpp::plugins(openmp)]]


// extracted from rcpp.gen.dist.clusters
// [[Rcpp::export]]
IntegerVector getEntities(NumericMatrix ma) {

  auto start = high_resolution_clock::now();


  int rows = ma.rows();
  int entity = 0;
  IntegerVector entities(rows, 0);
  for (int i = 0; i < rows; i++) {
    if(entities[i]!=0){
      continue;
    }
    entity += 1;
    entities[i] = entity;
    for(int j = i+1; j < rows; j++) {
      bool cmp = true;
      for(int k = 0; k < rows; k++){
        cmp = cmp && (ma(k,i)==ma(k,j));
      }
      if(cmp){
        entities[j]= entity;
      }
    }
  }
  
  auto stop = high_resolution_clock::now();
  auto duration = duration_cast<microseconds>(stop - start);
  cout << "Inside getEntities(): t = " << duration.count()/1000000.0 << " secs" << endl;

  return(entities);
}


///////// part of tdbscan
// Find points closer than eps from P
// // [[Rcpp::export]]
inline IntegerVector epsN(NumericVector LP, double d1){
  
  // hunch: creating the vector of indices just to discard most of them again is very slow

  // auto start = high_resolution_clock::now();

  // point indices (1,2,3,..., n) to give all local points within eps indices  
  IntegerVector epsP = seq(1, LP.size());
  
  // auto stop = high_resolution_clock::now();
  // auto duration = duration_cast<microseconds>(stop - start);
  // cout << "Inside epsN(): t = " << duration.count()/1000000.0 << " secs for n=" << LP.size() << endl;
  return epsP[LP <= d1];


}

///////// Why this conc if it is a function
//Concatenate IntegerVectors
// // [[Rcpp::export]]
inline IntegerVector conc(IntegerVector x, IntegerVector y){
  IntegerVector out=no_init(x.size()+y.size());
  std::merge( x.begin(), x.end(), y.begin(), y.end(), out.begin() ) ;
  return out;
}

////////// Returns 1 or 0 if any value of x is T/F
// // [[Rcpp::export]]
inline bool is_any_f(LogicalVector x){
  return is_true(any(x == false));
}

////////// output is a vector with suitable cells numbered by cluster name

// Expand cluster
// [[Rcpp::export]]
IntegerVector Tdbscan(NumericMatrix D, double d1, double minPts){

  auto start = high_resolution_clock::now();


  int C = 0;
  int n = D.nrow();
  IntegerVector PC(n);
  LogicalVector PM(n);
  // Clustering procedure
  for(int i = 0; i < n; ++i){
    if(!PM[i]){
      PM[i] = true;
      NumericVector LP = D(i,_);
      IntegerVector NP = epsN(LP, d1) - 1;
      if(NP.size() < minPts){
        //Considered as noise
        PC[i] = 0;
      } else {
        //Define a new cluster
        C++;
        PC[i] = C;
        IntegerVector tovisit = NP;
        IntegerVector seeds = NP;
        //Select points that belong to that cluster
        while(is_any_f(PM[tovisit])){
          //Visiting neighbours
          int m = tovisit.size();
          for(int j = 0; j < m; ++j){
            int Pp = tovisit[j];
            if(!PM[Pp]){
              PM[Pp] = true;
              //Finding neighbours of Pp
              IntegerVector NPp = epsN(D(Pp,_), d1) - 1;
              NP = unique(conc(NP, NPp));
              if(NPp.size() >= minPts){
                seeds = unique(conc(seeds, NPp));
              }
            }
          }
          tovisit = setdiff(NP, tovisit);
        }
        //Rcout << "The cluster number " << C << " has " << NP.size() << " elements"<< std::endl;
        for(int k = 0; k < NP.size(); ++k){
          if(!(PC[NP[k]] > 0)){
            PC[NP[k]] = C;
          }
        }
      }
    }
  }


  auto stop = high_resolution_clock::now();
  auto duration = duration_cast<microseconds>(stop - start);
  cout << "Inside Tdbscan(): t = " << duration.count()/1000000.0 << " secs" << endl;


  return PC;
}



////////// output is a vector with suitable cells numbered by cluster name

// minPts = 1 when this function is called from speciation.R and evolution.R
// D = matrix where each entry is the distance between that cell and all other cells
// distances = dispersal values, length == length(species_presence)
// Expand cluster
// [[Rcpp::export]]
IntegerVector Tdbscan_variable(NumericMatrix D, NumericVector distances, double minPts){
  
  
  ////////////
  auto start = high_resolution_clock::now();
  // cout << "\n\n--------";
  // cout << "\nD Matrix:\t rows: " << D.nrow() << "\t cols: " << D.ncol() << "\n";
  // cout << "distances Vector: " << distances.size() << "\n";
  ////////////
  
  
  // initialise cluster assignments
  int C = 0;
  int n = D.nrow();

  
  // vector of cluster assignments -- need to fully understand this
  IntegerVector PC(n);
  
  // vector to mask out points already inspected
  LogicalVector PM(n);
  
  
  // cout << "Now looping over n = " << n << " rows of D:\n";
  // Clustering procedure
  for(int i = 0; i < n; ++i){
    
    // if this point has not already been inspected, inspect and set to true
    if(!PM[i]){
      PM[i] = true;
      
      
      // D(i,_) == vector of distances from point i to all other points. size= D.ncol()
      // LP == local points
      NumericVector LP = D(i,_);
      
      
      // *** returns indices (1,2,3,..., n) of points within epsilon radius 
      // (-1 as cpp counts from 0; R from 1)
      // NP == neighbour points
      IntegerVector NP = epsN(LP, distances[i]) - 1;
      
      
      // ***  distances[i] == particular epsilon for that cell???  ***
      // cout << "i = " << i << "\n\n";
      // cout << "#local points: " << LP.size() << "\n";
      // cout << "min distance in LP: " << min(LP) << ", and max: " << max(LP) << "\n";
      // cout << "epsilon = " << distances[i] << "\n";
      // cout << "#neighbours: " << NP.size() << "\n";
      // cout << "#neighbours/#local points: " << double(NP.size())/LP.size() << "\n\n";
      
      
      // if(i > 0 && i <= 10){
      // }
      
      
      // if a small number of neighbours within eps, consider the point noise - cluster ID: 0
      // but this will never be the case since minPts is always =1
      if(NP.size() < minPts){
        PC[i] = 0;
      } else {
        
        // Define a new cluster
        C++;
        PC[i] = C;
        
        // neighbour points to inspect (visit)
        IntegerVector tovisit = NP;
        IntegerVector seeds = NP;
        
        
        // Select points that belong to that cluster
        
        // aka 'loop through neighbours until all points in tovisit are positive'
        // cout << "Now looping through i's " << tovisit.size() << " neighbours that are not already assigned a cluster \n";
        while(is_any_f(PM[tovisit])){
          
          // Visiting neighbours
          int m = tovisit.size();
          // cout << "#unassigned neighbours: " << m <<"\n";
          
          for(int j = 0; j < m; ++j){
            
            // index of the current neighbour
            int Pp = tovisit[j];
            
            // if this neighbour has not been visited, mark it as so
            if(!PM[Pp]){
              PM[Pp] = true;
              
              
              // Finding neighbours of Pp
              IntegerVector NPp = epsN(D(Pp,_), distances[Pp]) - 1;
              
              // Add Pp's neighbours to full list of cluster points
              NP = unique(conc(NP, NPp));
              
              // if Pp is a core point, expand the cluster further
              if(NPp.size() >= minPts){
                seeds = unique(conc(seeds, NPp));
              }
            }
          }
          // elements in NP that are not in tovisit
          tovisit = setdiff(NP, tovisit);
          
          
          
        }
        
        
        // cout << "\nThe cluster number " << C << " has " << NP.size() << " elements"<< "\n\n";
        
        
        for(int k = 0; k < NP.size(); ++k){
          if(!(PC[NP[k]] > 0)){
            PC[NP[k]] = C;
          }
        }
      }
    }
  }
  auto stop = high_resolution_clock::now();
  auto duration = duration_cast<microseconds>(stop - start);
  cout << "Inside Tdbscan_variable(): t = " << duration.count()/1000000.0 << " secs" << endl;
  return PC;
}

// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
// `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  `  
// special version for when length(species_presence) > 2000 



// find neighbour indices for the ith row of D

// there could probably be an even more efficient way of doing this without sending the whole of D in?

// inline tells the compiler this is a small 
// helper function and it may be worth inserting directly where it is called.
inline std::vector<int> find_neighbours_cpp(const NumericMatrix& D, int i, double eps) {

  // initialise list to hold up to m neighbour (j) indices 
  int m = D.ncol();
  std::vector<int> j_idx_withinEps;
  j_idx_withinEps.reserve(m);

  // save the indices of js within epsilon
  for (int j = 0; j < m; ++j) {
    if (D(i, j) <= eps) j_idx_withinEps.push_back(j);           // push_back equivalent to python's .append
  }
  return j_idx_withinEps;
}

// [[Rcpp::export]]
IntegerVector Tdbscan_variable_parallel(const NumericMatrix& D,
                                            const NumericVector& distances,
                                            int minPts) {

  auto start = high_resolution_clock::now();

  int n = D.nrow();
  if (distances.size() != n) stop("distances must have length nrow(D)");

  // initilialise neighbour list for each row of D
  std::vector<std::vector<int>> neighbours(n);

  // in parallel, find the neighbour indices for each row
  // *** keeping everything in C++ native dtypes
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic)
  #endif
  for (int i = 0; i < n; ++i) {
    neighbours[i] = find_neighbours_cpp(D, i, distances[i]);
  }

  // initialise vector of cluster assignments
  std::vector<int> cluster(n, 0);
  int C = 0;

  // initialise vector to mask inspected points
  std::vector<uint8_t> visited(n, 0);

  // clustering procedure
  for (int i = 0; i < n; ++i) {

    // if this point has not already been inspected, inspect and set to true
    if (visited[i]) continue;
    visited[i] = 1;


    // collect the cached neighbour list for point i  (NP previously)
    const auto& Ni = neighbours[i];

    // if a small number of neighbours within eps, consider the point noise - cluster ID: 0
    if ((int)Ni.size() < minPts) {
      cluster[i] = 0;
      continue;
    }
 
    // starting a new cluster
    ++C;
    cluster[i] = C;

    // vector of neighbours to identify as core or edge points
    std::vector<int> tovisit = Ni;

    // moving index to track neighbour processing
    size_t head = 0;


    // loop through all neighbours until every neighbour processed
    // uses less R-based code and reduces redefining vectors at every iteration
    while (head < tovisit.size()) {

      // index of current neighbour j
      int j = tovisit[head++];

      // if neighbour has not been visited
      if (!visited[j]) {

        // mark as visited
        visited[j] = 1;

        // look up cached neighbours
        const auto& Nj = neighbours[j];

        // if j itself is a core point, add its neighbours k to the tovisit queue
        if ((int)Nj.size() >= minPts) {
          for (int k : Nj) {
            if (!visited[k]) tovisit.push_back(k);
          }
        }
      }
      
      // if neighbour j still unassigned a cluster, assign it to the current cluster
      if (cluster[j] == 0) cluster[j] = C;
    }
  }

  
  auto stop = high_resolution_clock::now();
  auto duration = duration_cast<microseconds>(stop - start);
  cout << "Inside Tdbscan_variable_parallel(): t = " << duration.count()/1000000.0 << " secs" << endl;

  // return back in an Rcpp dtype
  return wrap(cluster);
}