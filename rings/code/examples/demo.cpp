#include <iostream>
#include <string>
#include <utility>
#include <vector>

#include "rings/integer.hpp"
#include "rings/gfp.hpp"
#include "rings/rational.hpp"
#include "rings/polynomial.hpp"
#include "algorithms/gcd.hpp"
#include "algorithms/extended_gcd.hpp"
#include "algorithms/primality.hpp"
#include "algorithms/factorization.hpp"
#include "validation/validation.hpp"

namespace {

void print_separator() {
    std::cout << "------------------------------------------------------------\n";
}

void print_title(const std::string& title) {
    print_separator();
    std::cout << title << "\n";
    print_separator();
}

template<typename T>
void print_factorization(const FactorizationResult<T>& result) {
    if (result.factors.empty()) {
        std::cout << "(empty)";
        return;
    }

    for (std::size_t i = 0; i < result.factors.size(); ++i) {
        if (i > 0) {
            std::cout << " * ";
        }
        std::cout << result.factors[i];
    }
}

void demo_integer_pair(const Integer& a, const Integer& b) {
    std::cout << "Input integers:\n";
    std::cout << "a = " << a << ", b = " << b << "\n";

    if (b == Integer::zero()) {
        std::cout << "Second argument is zero, division demo is skipped.\n";
        std::cout << "gcd(a, 0) = " << a << "\n\n";
        return;
    }

    auto div = divide(a, b);
    auto d = gcd(a, b);
    auto ext = extended_gcd(a, b);

    std::cout << "Division with remainder:\n";
    std::cout << a << " = " << b << " * " << div.quotient
              << " + " << div.remainder << "\n";

    std::cout << "norm(b) = " << norm(b)
              << ", norm(r) = " << norm(div.remainder) << "\n";

    std::cout << "Reconstruction valid: "
              << (check_reconstruction(a, b) ? "true" : "false") << "\n";

    std::cout << "Remainder norm valid: "
              << (check_remainder_norm(a, b) ? "true" : "false") << "\n";

    std::cout << "gcd(a, b) = " << d << "\n";

    std::cout << "Extended gcd result:\n";
    std::cout << "x = " << ext.x << ", y = " << ext.y << "\n";
    std::cout << ext.gcd << " = "
              << a << " * " << ext.x
              << " + " << b << " * " << ext.y << "\n";

    std::cout << "Bezout identity valid: "
              << ((ext.gcd == a * ext.x + b * ext.y) ? "true" : "false") << "\n\n";
}

template<typename Field>
void demo_polynomial_pair(
    const Polynomial<Field>& p,
    const Polynomial<Field>& q,
    const std::string& label
) {
    std::cout << label << "\n";
    std::cout << "p(x) = " << p << "\n";
    std::cout << "q(x) = " << q << "\n";

    if (q == Polynomial<Field>::zero()) {
        std::cout << "Second polynomial is zero, division demo is skipped.\n";
        std::cout << "gcd(p, 0) = " << p << "\n\n";
        return;
    }

    auto div = divide(p, q);
    auto d = gcd(p, q);
    auto ext = extended_gcd(p, q);

    std::cout << "Division with remainder:\n";
    std::cout << "p(x) = q(x) * s(x) + r(x)\n";
    std::cout << "s(x) = " << div.quotient << "\n";
    std::cout << "r(x) = " << div.remainder << "\n";

    std::cout << "norm(q) = " << norm(q)
              << ", norm(r) = " << norm(div.remainder) << "\n";

    std::cout << "Reconstruction valid: "
              << (check_reconstruction(p, q) ? "true" : "false") << "\n";

    std::cout << "Remainder norm valid: "
              << (check_remainder_norm(p, q) ? "true" : "false") << "\n";

    std::cout << "gcd(p, q) = " << d << "\n";

    std::cout << "Extended gcd result:\n";
    std::cout << "u(x) = " << ext.x << "\n";
    std::cout << "v(x) = " << ext.y << "\n";
    std::cout << "Bezout form:\n";
    std::cout << ext.gcd << " = (" << p << ") * (" << ext.x
              << ") + (" << q << ") * (" << ext.y << ")\n";

    std::cout << "Bezout identity valid: "
              << ((ext.gcd == p * ext.x + q * ext.y) ? "true" : "false") << "\n\n";
}

void demo_integer_section() {
    print_title("1. Integer ring Z");

    demo_integer_pair(Integer(252), Integer(105));
    demo_integer_pair(Integer(391), Integer(299));
    demo_integer_pair(Integer(12345), Integer(54321));
    demo_integer_pair(Integer(-84), Integer(18));

    std::cout << "Batch check for integer division properties:\n";
    std::vector<Integer> values{
        Integer(-10), Integer(-7), Integer(-3),
        Integer(-1), Integer(0), Integer(1),
        Integer(2), Integer(5), Integer(9), Integer(14)
    };

    std::cout << "check_division_properties(values) = "
              << (check_division_properties(values) ? "true" : "false") << "\n\n";
}

void demo_gf2_polynomials() {
    print_title("2. Polynomials over GF(2)");

    using F2 = GFp<2>;
    using Poly = Polynomial<F2>;

    {
        Poly p{F2(1), F2(1), F2(0), F2(1)};
        Poly q{F2(1), F2(0), F2(1)};
        demo_polynomial_pair(p, q, "Example A");
    }

    {
        Poly p{F2(1), F2(0), F2(1), F2(1), F2(1)};
        Poly q{F2(1), F2(1), F2(1)};
        demo_polynomial_pair(p, q, "Example B");
    }

    {
        Poly p{F2(0), F2(1), F2(1), F2(0), F2(1)};
        Poly q{F2(1), F2(1)};
        demo_polynomial_pair(p, q, "Example C");
    }
}

void demo_gf5_polynomials() {
    print_title("3. Polynomials over GF(5)");

    using F5 = GFp<5>;
    using Poly = Polynomial<F5>;

    {
        Poly p{F5(1), F5(2), F5(0), F5(1)};
        Poly q{F5(1), F5(0), F5(1)};
        demo_polynomial_pair(p, q, "Example A");
    }

    {
        Poly p{F5(4), F5(1), F5(3), F5(2), F5(1)};
        Poly q{F5(2), F5(0), F5(1)};
        demo_polynomial_pair(p, q, "Example B");
    }

    {
        Poly p{F5(3), F5(4), F5(1)};
        Poly q{F5(2), F5(1)};
        demo_polynomial_pair(p, q, "Example C");
    }
}

void demo_field_section() {
    print_title("4. Basic arithmetic in finite fields");

    using F2 = GFp<2>;
    using F5 = GFp<5>;

    {
        F2 a(1);
        F2 b(1);

        std::cout << "GF(2):\n";
        std::cout << "a = " << a << ", b = " << b << "\n";
        std::cout << "a + b = " << (a + b) << "\n";
        std::cout << "a - b = " << (a - b) << "\n";
        std::cout << "a * b = " << (a * b) << "\n";
        std::cout << "b / a = " << (b / a) << "\n\n";
    }

    {
        F5 a(7);
        F5 b(4);

        std::cout << "GF(5):\n";
        std::cout << "a = " << a << " (from 7 mod 5), "
                  << "b = " << b << "\n";
        std::cout << "a + b = " << (a + b) << "\n";
        std::cout << "a - b = " << (a - b) << "\n";
        std::cout << "a * b = " << (a * b) << "\n";
        std::cout << "b inverse = " << b.inverse() << "\n";
        std::cout << "a / b = " << (a / b) << "\n\n";
    }
}

void demo_extended_integer_table() {
    print_title("5. Several extended gcd examples in Z");

    std::vector<std::pair<Integer, Integer>> pairs{
        {Integer(30), Integer(18)},
        {Integer(101), Integer(23)},
        {Integer(144), Integer(89)},
        {Integer(414), Integer(662)}
    };

    for (const auto& [a, b] : pairs) {
        auto r = extended_gcd(a, b);

        std::cout << "a = " << a << ", b = " << b << "\n";
        std::cout << "gcd = " << r.gcd
                  << ", x = " << r.x
                  << ", y = " << r.y << "\n";
        std::cout << "Check: "
                  << a << " * " << r.x
                  << " + " << b << " * " << r.y
                  << " = " << (a * r.x + b * r.y) << "\n\n";
    }
}

void demo_integer_primality() {
    print_title("6. Primality of integers");

    std::vector<Integer> numbers{
        Integer(-7),
        Integer(0),
        Integer(1),
        Integer(2),
        Integer(3),
        Integer(4),
        Integer(17),
        Integer(21),
        Integer(97),
        Integer(1001)
    };

    for (const auto& n : numbers) {
        std::cout << "n = " << n
                  << ", is_prime = "
                  << (is_prime_element(n) ? "true" : "false") << "\n";
    }

    std::cout << "\n";
}

void demo_integer_factorization() {
    print_title("7. Integer factorization");

    std::vector<Integer> numbers{
        Integer(-84),
        Integer(2),
        Integer(18),
        Integer(84),
        Integer(97),
        Integer(360),
        Integer(1001)
    };

    for (const auto& n : numbers) {
        std::cout << "n = " << n << "\n";
        std::cout << "factorization: ";
        print_factorization(factorize(n));
        std::cout << "\n\n";
    }
}

template<std::size_t P>
void demo_polynomial_irreducibility_block(
    const std::string& title,
    const std::vector<Polynomial<GFp<P>>>& polys
) {
    using Poly = Polynomial<GFp<P>>;

    print_title(title);

    for (std::size_t i = 0; i < polys.size(); ++i) {
        const Poly& f = polys[i];
        std::cout << "Polynomial " << (i + 1) << ": " << f << "\n";
        std::cout << "degree = " << f.degree() << "\n";
        std::cout << "irreducible = " << (is_irreducible<P>(f) ? "true" : "false") << "\n";
        std::cout << "factorization: ";
        print_factorization(factorize<P>(f));
        std::cout << "\n\n";
    }
}

void demo_irreducibility_and_factorization_gf2() {
    using F2 = GFp<2>;
    using Poly = Polynomial<F2>;

    std::vector<Poly> polys{
        Poly{F2(1), F2(1)},
        Poly{F2(1), F2(1), F2(1)},
        Poly{F2(1), F2(0), F2(1)},
        Poly{F2(1), F2(1), F2(0), F2(1)},
        Poly{F2(1), F2(0), F2(0), F2(1), F2(1)}
    };

    demo_polynomial_irreducibility_block<2>(
        "8. Irreducibility and factorization in GF(2)[x]",
        polys
    );
}

void demo_irreducibility_and_factorization_gf5() {
    using F5 = GFp<5>;
    using Poly = Polynomial<F5>;

    std::vector<Poly> polys{
        Poly{F5(1), F5(1)},
        Poly{F5(2), F5(0), F5(1)},
        Poly{F5(1), F5(2), F5(0), F5(1)},
        Poly{F5(4), F5(1), F5(3), F5(2), F5(1)},
        Poly{F5(3), F5(4), F5(1)}
    };

    demo_polynomial_irreducibility_block<5>(
        "9. Irreducibility and factorization in GF(5)[x]",
        polys
    );
}

void demo_rational_polynomial_division() {
    print_title("10. Polynomial division over Q");

    using Q = Rational;
    using PolyQ = Polynomial<Q>;

    PolyQ a{Q(1), Q(1), Q(1), Q(1), Q(1), Q(1)};
    PolyQ b{Q(2), Q(0), Q(1)};

    PolyQ expected_q{Q(-1), Q(-1), Q(1), Q(1)};
    PolyQ expected_r{Q(3), Q(3)};

    auto div = divide(a, b);

    std::cout << "a(x) = " << a << "\n";
    std::cout << "b(x) = " << b << "\n";
    std::cout << "computed quotient = " << div.quotient << "\n";
    std::cout << "computed remainder = " << div.remainder << "\n";
    std::cout << "expected quotient = " << expected_q << "\n";
    std::cout << "expected remainder = " << expected_r << "\n";
    std::cout << "quotient correct = " << (div.quotient == expected_q ? "true" : "false") << "\n";
    std::cout << "remainder correct = " << (div.remainder == expected_r ? "true" : "false") << "\n";
    std::cout << "reconstruction correct = "
              << (a == b * div.quotient + div.remainder ? "true" : "false") << "\n";

    bool remainder_ok =
        (div.remainder == PolyQ::zero()) ||
        (norm(div.remainder) < norm(b));

    std::cout << "remainder norm correct = "
              << (remainder_ok ? "true" : "false") << "\n\n";
}

void demo_combined_table() {
    print_title("11. Combined summary examples");

    {
        Integer n(84);
        std::cout << "Integer example:\n";
        std::cout << "n = " << n << "\n";
        std::cout << "is_prime = " << (is_prime_element(n) ? "true" : "false") << "\n";
        std::cout << "factorization = ";
        print_factorization(factorize(n));
        std::cout << "\n\n";
    }

    {
        Integer n(97);
        std::cout << "Integer example:\n";
        std::cout << "n = " << n << "\n";
        std::cout << "is_prime = " << (is_prime_element(n) ? "true" : "false") << "\n";
        std::cout << "factorization = ";
        print_factorization(factorize(n));
        std::cout << "\n\n";
    }

    {
        using F2 = GFp<2>;
        using Poly = Polynomial<F2>;

        Poly f{F2(1), F2(0), F2(1)};
        std::cout << "Polynomial over GF(2):\n";
        std::cout << "f(x) = " << f << "\n";
        std::cout << "irreducible = " << (is_irreducible<2>(f) ? "true" : "false") << "\n";
        std::cout << "factorization = ";
        print_factorization(factorize<2>(f));
        std::cout << "\n\n";
    }

    {
        using F5 = GFp<5>;
        using Poly = Polynomial<F5>;

        Poly f{F5(1), F5(2), F5(0), F5(1)};
        std::cout << "Polynomial over GF(5):\n";
        std::cout << "f(x) = " << f << "\n";
        std::cout << "irreducible = " << (is_irreducible<5>(f) ? "true" : "false") << "\n";
        std::cout << "factorization = ";
        print_factorization(factorize<5>(f));
        std::cout << "\n\n";
    }
}

} // namespace

int main() {
    std::cout << "============================================================\n";
    std::cout << "DEMONSTRATION OF EUCLIDEAN RINGS, PRIMALITY AND FACTORIZATION\n";
    std::cout << "============================================================\n\n";

    demo_integer_section();
    demo_gf2_polynomials();
    demo_gf5_polynomials();
    demo_field_section();
    demo_extended_integer_table();
    demo_integer_primality();
    demo_integer_factorization();
    demo_irreducibility_and_factorization_gf2();
    demo_irreducibility_and_factorization_gf5();
    demo_rational_polynomial_division();
    demo_combined_table();

    print_separator();
    std::cout << "Demo completed successfully.\n";
    print_separator();

    return 0;
}