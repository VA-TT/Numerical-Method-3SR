#ifndef PROBABILITY_H
#define PROBABILITY_H

inline unsigned long long factorial(int x) {
  assert(x >= 0 && "X must be >= 0");
  assert(x <= 20 && "factorial overflow");

  if (x == 0)
    return 1;

  return static_cast<unsigned long long>(x) * factorial(x - 1);
}

#endif
