#pragma once

template<typename T>
struct DivisionResult {
    T quotient;
    T remainder;
};

template<typename T>
struct ExtendedGCDResult {
    T gcd;
    T x;
    T y;
};