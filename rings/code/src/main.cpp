#include <iostream>

#include "rings/integer.hpp"
#include "rings/gfp.hpp"
#include "rings/rational.hpp"
#include "rings/polynomial.hpp"
#include "algorithms/gcd.hpp"
#include "algorithms/extended_gcd.hpp"
#include "algorithms/primality.hpp"
#include "algorithms/factorization.hpp"

template<typename T>
void print_factorization(const FactorizationResult<T>& result) {
    for (std::size_t i = 0; i < result.factors.size(); ++i) {
        if (i > 0) {
            std::cout << " * ";
        }
        std::cout << result.factors[i];
    }
}

int main() {
    std::cout << "=== Euclidean Rings in C++20 ===\n\n";

    {
        Integer a(252);
        Integer b(105);

        auto d = gcd(a, b);
        auto ext = extended_gcd(a, b);

        std::cout << "[Z] gcd(" << a << ", " << b << ") = " << d << "\n";
        std::cout << "[Z] Bezout: "
                  << ext.gcd << " = "
                  << a << " * " << ext.x
                  << " + " << b << " * " << ext.y << "\n";
        std::cout << "[Z] 97 is prime: "
                  << (is_prime_element(Integer(97)) ? "true" : "false") << "\n";
        std::cout << "[Z] factorization of 84: ";
        print_factorization(factorize(Integer(84)));
        std::cout << "\n\n";
    }

    {
        using F2 = GFp<2>;
        using Poly = Polynomial<F2>;

        Poly p{F2(1), F2(1), F2(0), F2(1)};
        Poly q{F2(1), F2(0), F2(1)};

        auto d = gcd(p, q);

        std::cout << "[GF(2)[x]] p(x) = " << p << "\n";
        std::cout << "[GF(2)[x]] q(x) = " << q << "\n";
        std::cout << "[GF(2)[x]] gcd(p, q) = " << d << "\n";
        std::cout << "[GF(2)[x]] p is irreducible: "
                  << (is_irreducible<2>(p) ? "true" : "false") << "\n";
        std::cout << "[GF(2)[x]] factorization of q: ";
        print_factorization(factorize<2>(q));
        std::cout << "\n\n";
    }

    {
        using PolyQ = Polynomial<Rational>;

        PolyQ a{
            Rational(1), Rational(1), Rational(1),
            Rational(1), Rational(1), Rational(1)
        };

        PolyQ b{
            Rational(2), Rational(0), Rational(1)
        };

        auto div = divide(a, b);

        std::cout << "[Q[x]] a(x) = " << a << "\n";
        std::cout << "[Q[x]] b(x) = " << b << "\n";
        std::cout << "[Q[x]] quotient = " << div.quotient << "\n";
        std::cout << "[Q[x]] remainder = " << div.remainder << "\n";
        std::cout << "[Q[x]] reconstruction correct: "
                  << (a == b * div.quotient + div.remainder ? "true" : "false") << "\n";
    }

    return 0;
}