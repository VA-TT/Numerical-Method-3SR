#ifndef PROBABILITY_H
#define PROBABILITY_H

#include <cassert>
unsigned long long factorial(unsigned int x) {
  assert(x >= 1 && "X must be >=1");
  if (x == 1)
    return 1;
  return x * factorial(x - 1);
}

#endif
