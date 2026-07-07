// Copyright (c) 2020, ETH Zurich

#include <algorithm>
#include <Rcpp.h>
using namespace Rcpp;
// [[Rcpp::plugins(cpp11)]]

// [[Rcpp::depends(BH)]]
#include <boost/heap/fibonacci_heap.hpp>
#include <boost/array.hpp>


// for timers and printing statements
#include <iostream>
#include <chrono>
using namespace std;
using namespace std::chrono;

// node in graph, id's shall match cell id
struct node
{
  int id;
  double dist;
  node(int i, double d)
    : id(i),
      dist(d)
  { }

  // invert operator to get a min-heap out of the boost implementation (by default a max-heap)
  bool operator<(node const & rhs) const
  {
    return dist > rhs.dist;
  }
};

// [[Rcpp::export]]
Rcpp::NumericMatrix get_distance_matrix(const IntegerVector habitable_cells,
                                        const int num_cells,
                                        const IntegerVector dist_p,
                                        const IntegerVector dist_i,
                                        const NumericVector dist_x,
                                        const double max_distance) {

  auto start = high_resolution_clock::now();


  int i,j;
  int n = habitable_cells.length();
  Rcpp::NumericMatrix distance_matrix(n, n);


  // map each global cell ID to a position in the habitable_cells vector
  int *habitable_index = new int[num_cells];
  
  // initialize to -1, so that index will match actual position 0 to num_cells - 1
  std::fill(habitable_index, habitable_index + num_cells, -1);

  // assume habitable cells are ordered
  // 0 for inhabitable cells
  // index for habitable cells
  for(i = 0; i < n; i++) {
    habitable_index[habitable_cells[i] - 1] = i;
  }

  // initialize inf distances
  for(i = 0; i < n; i++) {
    for(j = 0; j < n; j++) {
      distance_matrix(i,j) = R_PosInf;
    }
  }
  // set distance matrix for every node,
  // beware "of by one" for habitable cells to indices
  for(i = 0; i < n; i++) {
    boost::heap::fibonacci_heap<node> fib_heap;
    boost::heap::fibonacci_heap<node>::handle_type *nodes = new 
    boost::heap::fibonacci_heap<node>::handle_type[num_cells];
    
    if(i%100==0){    
      cout << "dist_p size: " << dist_p.size() << "\n";
      cout << "dist_i size: " << dist_i.size() << "\n";
      cout << "dist_x size: " << dist_x.size() << "\n";
  }


    // initialise count of how many habitable targets have been found
    int neighbours_found = 0;

    // track which cells have been visited
    bool *visited = new bool[num_cells];
    std::fill(visited, visited + num_cells, false);

    // THE SEARCH BEGINS
    // at the source habitable cell i , with distance 0 to itself
    int cell = habitable_cells[i] - 1;
    nodes[cell] = fib_heap.push(node(cell, 0.0));


    // Continue while:
      // there are still nodes to explore,
      // the closest node is within max_distance,
      // not all habitable cells have already been found
    while(!fib_heap.empty() && fib_heap.top().dist <= max_distance && neighbours_found < n){

      // current cell (node) 
      node current = fib_heap.top();
      visited[current.id] = true;

      // if this cell is habitable:
        // store its distance from the source in the matrix and remove from the heap
      if(habitable_index[current.id] != -1){
        distance_matrix(i, habitable_index[current.id]) = current.dist;
        neighbours_found++;
      }
      fib_heap.pop();


      // loop over each OF CURRENT'S neighbours; store the shortest distance to it
      for(j = dist_p[current.id]; j < dist_p[current.id + 1]; j++){

        if (i %100==0){        cout << "for neighbour j = " << j << ", dist_i[j] = " << dist_i[j] 
        << ", dist_x[j] = " << dist_x[j] << "\n";}


        // neighbour index
        int neighbour = dist_i[j];

        // additional distance from current to neighbour j
        double neighbour_dist = dist_x[j];

        // current.dist == distance from source to current cell
        // new_dist(i→j) = current.dist(i → current) + edge weight(current → j)
        double new_dist = current.dist + neighbour_dist;

        // first time visiting this neighbour, add it to the heap with its distance
        if(!nodes[neighbour].node_){
          nodes[neighbour] = fib_heap.push(node(neighbour, new_dist));
        } 
        
        // If the neighbor is already in the heap but this path is shorter, 
          // update its distance and adjust its priority in the heap.
        else if ( !visited[neighbour] && new_dist < (*nodes[neighbour]).dist ) {
          // fib_heap.increase is called as in increase priority
          (*nodes[neighbour]).dist = new_dist;
          fib_heap.increase(nodes[neighbour]);
        }
      }
    }

    // clean up the temporary arrays for this source cell
    delete[] nodes;
    delete[] visited;
  }
  // free the global lookup array
  delete[] habitable_index;
  
  rownames(distance_matrix) = as<CharacterVector>(habitable_cells);
  colnames(distance_matrix) = as<CharacterVector>(habitable_cells);


  auto stop = high_resolution_clock::now();
  auto duration = duration_cast<microseconds>(stop - start);
  cout << "Inside get_distance_matrix(): t = " << duration.count()/1000000.0 << " secs" << endl;


  return(distance_matrix);
}
