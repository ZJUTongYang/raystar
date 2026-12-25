// Print the lengths (in cells) of all locally shortest paths up to a length.
// usage: enumerate_paths <map.pgm> <sx> <sy> <gx> <gy> <max length> <0|1: allow self-crossing>
#include "reference.hpp"

#include <cstdio>
#include <iostream>

int main(int argc, char** argv) {
  if (argc != 8) {
    std::cerr << "usage: " << argv[0] << " <map.pgm> <sx> <sy> <gx> <gy> <max length> <0|1>\n";
    return 2;
  }
  try {
    const reference::World w = reference::loadPgm(argv[1], 128);
    reference::TautOracle oracle(
      w, {std::atoi(argv[2]), std::atoi(argv[3])}, {std::atoi(argv[4]), std::atoi(argv[5])});
    for (const auto& p : oracle.enumerate(1000000, std::atoi(argv[7]) != 0, std::atof(argv[6]))) {
      std::printf("%.9f\n", reference::length(p));
    }
  } catch (const std::exception& e) {
    std::cerr << "error: " << e.what() << "\n";
    return 2;
  }
  return 0;
}
