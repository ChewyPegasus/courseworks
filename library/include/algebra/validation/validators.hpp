#pragma once

// Run-time validation of the semantic axioms that concepts cannot express.
//   GroupAxiomValidator - exhaustive check on a finite group (first project);
//   RingAxiomValidator  - check on a sample of elements (finite or infinite ring);
//   check_division      - Euclidean division property (second project).

#include <string>
#include <vector>

#include "../core/concepts.hpp"
#include "../core/format.hpp"
#include "../core/results.hpp"
#include "../rings/gcd.hpp"

namespace algebra {

template<Group G>
class GroupAxiomValidator {
public:
    explicit GroupAxiomValidator(std::vector<G> elements) : elements_(std::move(elements)) {}

    ValidationResult check_closure() const {
        for (const auto& a : elements_)
            for (const auto& b : elements_)
                if (!contains(a * b))
                    return fail("closure", to_string(a) + " * " + to_string(b));
        return {true, "closure", std::nullopt};
    }

    ValidationResult check_associativity() const {
        for (const auto& a : elements_)
            for (const auto& b : elements_)
                for (const auto& c : elements_)
                    if ((a * b) * c != a * (b * c))
                        return fail("associativity", to_string(a) + ", " + to_string(b) + ", " + to_string(c));
        return {true, "associativity", std::nullopt};
    }

    ValidationResult check_identity() const {
        const G e = G::identity();
        for (const auto& a : elements_)
            if (a * e != a || e * a != a) return fail("identity", to_string(a));
        return {true, "identity", std::nullopt};
    }

    ValidationResult check_inverse() const {
        const G e = G::identity();
        for (const auto& a : elements_) {
            G inv = a.inverse();
            if (a * inv != e || inv * a != e) return fail("inverse", to_string(a));
        }
        return {true, "inverse", std::nullopt};
    }

    std::vector<ValidationResult> validate_all() const {
        return {check_closure(), check_associativity(), check_identity(), check_inverse()};
    }

private:
    std::vector<G> elements_;

    bool contains(const G& g) const { return std::find(elements_.begin(), elements_.end(), g) != elements_.end(); }
    static ValidationResult fail(std::string axiom, std::string example) { return {false, std::move(axiom), std::move(example)}; }
};

template<Ring R>
class RingAxiomValidator {
public:
    explicit RingAxiomValidator(std::vector<R> sample) : sample_(std::move(sample)) {}

    std::vector<ValidationResult> validate_all() const {
        std::vector<ValidationResult> results;
        results.push_back(check3("additive associativity", [](const R& a, const R& b, const R& c) { return (a + b) + c == a + (b + c); }));
        results.push_back(check2("additive commutativity", [](const R& a, const R& b) { return a + b == b + a; }));
        results.push_back(check1("additive identity", [](const R& a) { return a + zero<R>() == a; }));
        results.push_back(check1("additive inverse", [](const R& a) { return a + (-a) == zero<R>(); }));
        results.push_back(check3("multiplicative associativity", [](const R& a, const R& b, const R& c) { return (a * b) * c == a * (b * c); }));
        results.push_back(check1("multiplicative identity", [](const R& a) { return a * one<R>() == a && one<R>() * a == a; }));
        results.push_back(check3("distributivity", [](const R& a, const R& b, const R& c) {
            return a * (b + c) == a * b + a * c && (a + b) * c == a * c + b * c;
        }));
        if constexpr (CommutativeRing<R>)
            results.push_back(check2("commutativity", [](const R& a, const R& b) { return a * b == b * a; }));
        if constexpr (IntegralDomain<R>)
            results.push_back(check2("no zero divisors", [](const R& a, const R& b) {
                return is_zero(a) || is_zero(b) || !is_zero(a * b);
            }));
        if constexpr (EuclideanDomain<R>)
            results.push_back(check2("division with remainder", [](const R& a, const R& b) {
                if (is_zero(b)) return true;
                auto [q, r] = algebra_traits<R>::divmod(a, b);
                bool reconstructs = a == q * b + r;
                if constexpr (HasEuclideanNorm<R>)
                    return reconstructs && (is_zero(r) || algebra_traits<R>::norm(r) < algebra_traits<R>::norm(b));
                else
                    return reconstructs;
            }));
        return results;
    }

private:
    std::vector<R> sample_;

    template<typename P>
    ValidationResult check1(std::string name, P pred) const {
        for (const auto& a : sample_)
            if (!pred(a)) return {false, name, to_string(a)};
        return {true, name, std::nullopt};
    }
    template<typename P>
    ValidationResult check2(std::string name, P pred) const {
        for (const auto& a : sample_)
            for (const auto& b : sample_)
                if (!pred(a, b)) return {false, name, to_string(a) + "; " + to_string(b)};
        return {true, name, std::nullopt};
    }
    template<typename P>
    ValidationResult check3(std::string name, P pred) const {
        for (const auto& a : sample_)
            for (const auto& b : sample_)
                for (const auto& c : sample_)
                    if (!pred(a, b, c)) return {false, name, to_string(a) + "; " + to_string(b) + "; " + to_string(c)};
        return {true, name, std::nullopt};
    }
};

template<typename Results>
bool all_passed(const Results& results) {
    for (const auto& r : results)
        if (!r.passed) return false;
    return true;
}

} // namespace algebra
