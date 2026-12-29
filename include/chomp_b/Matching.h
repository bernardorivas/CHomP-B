// CHomP-B. MIT license. See LICENSE.
#pragma once

#include "Connection.h"

#include <limits>

namespace chomp_b {

// A geometry supplies the signed faces of a cell and the sign of a
// matched incidence. A face has a smaller ID than any of its cofaces.
// Critical cells are sorted by ID in each degree.
template<class Geometry>
class Matching {
protected:
    Matching() = default;
    using Index = std::size_t;
    using Grade = std::int64_t;
    Geometry geometry_;
    std::vector<Index> mate_;
    std::vector<std::vector<Index>> critical_;
    CellGrades grades_, pairs_;

private:
    // Eliminate a paired face x by adding -1/[y:x] times the boundary
    // of its mate y. The matched incidence is always a signed unit.
    template<class Visit>
    void replace(Index x, Visit visit) const {
        const Index y = mate_[x];
        const int factor = -geometry_.pivot_sign(x, y);
        geometry_.faces(y, [&](Index z, int sign) {
            if (z != x && mate_[z] >= z) visit(z, sign * factor);
        });
    }

    // Traverse only the gradient paths reached by the boundary of each
    // critical cell. Reverse DFS postorder combines all contributions to a
    // face before expanding it. The explicit stack handles long grid lines.
    template<class Scalar, class Add, class Emit>
    void project(Add add, Emit emit) const {
        bool adjacent = false;
        for (Index d = 1; d < critical_.size(); ++d)
            if (!critical_[d].empty() && !critical_[d - 1].empty()) adjacent = true;
        if (!adjacent) return;
        std::vector<unsigned char> state(mate_.size());
        std::vector<Scalar> values(mate_.size());
        std::vector<Index> stack, order;
        const Index finish = mate_.size();
        for (Index d = 1; d < critical_.size(); ++d) {
            const auto& rows = critical_[d - 1];
            if (rows.empty()) continue;
            for (Index j = 0; j < critical_[d].size(); ++j) {
                geometry_.faces(critical_[d][j], [&](Index x, int sign) {
                    if (mate_[x] < x) return;
                    stack.push_back(x);
                    add(values[x], Scalar(1), sign);
                });
                while (!stack.empty()) {
                    const Index x = stack.back();
                    stack.pop_back();
                    if (x >= finish) {
                        state[x - finish] = 2;
                        order.push_back(x - finish);
                    } else if (state[x] == 1) {
                        throw std::logic_error("Cyclic cubical matching.");
                    } else if (!state[x]) {
                        state[x] = 1;
                        stack.push_back(finish + x);
                        if (mate_[x] != x)
                            replace(x, [&](Index z, int) { stack.push_back(z); });
                    }
                }
                while (!order.empty()) {
                    const Index x = order.back();
                    order.pop_back();
                    state[x] = 0;
                    if (values[x] == 0) continue;
                    if (mate_[x] == x) {
                        const auto i = std::lower_bound(rows.begin(), rows.end(), x) - rows.begin();
                        emit(d, static_cast<Index>(i), j, values[x]);
                    } else {
                        replace(x, [&](Index z, int sign) { add(values[z], values[x], sign); });
                    }
                    values[x] = 0;
                }
            }
        }
    }

public:
    const CellGrades& grades() const { return grades_; }
    const CellGrades& pair_grades() const { return pairs_; }

    // Use an exact coefficient type for unbounded integral path sums.
    template<class Scalar, class Emit>
    void differential(Emit emit) const {
        static_assert(!std::numeric_limits<Scalar>::is_bounded,
                      "Integral path sums require an unbounded arithmetic type.");
        project<Scalar>([](Scalar& target, const Scalar& value, int sign) {
            if (sign > 0) target += value;
            else target -= value;
        }, emit);
    }

    // Stream the projected differential in the original critical-cell
    // order, before the algebraic reduction reorders generators by grade.
    template<class Emit>
    void differential_mod_two(Emit emit) const {
        project<unsigned char>([](unsigned char& a, unsigned char b, int) { a ^= b; }, emit);
    }

    // After geometric matching the residual same-grade differential may
    // still be nonzero. Apply ordinary filtered algebra only to this part.
    ConnectionMatrix connection_matrix(Grade prime, bool include_empty_grades = true) const {
        homology_detail::check_prime(prime);
        ChainEntries entries(grades_.size());
        auto emit = [&](Index d, Index i, Index j, Grade coefficient) {
            entries[d].emplace_back(i, j, coefficient);
        };
        if (prime == 2) {
            differential_mod_two(emit);
        } else {
            project<Grade>([prime](Grade& a, Grade b, int sign) {
                a += sign * b;
                if (a < 0) a += prime;
                if (a >= prime) a -= prime;
            }, emit);
        }
        auto result = chomp_b::connection_matrix(grades_, entries, prime);
        if (include_empty_grades) {
            for (const auto& group : pairs_)
                for (Grade g : group) {
                    auto& ranks = result.betti_by_grade[g];
                    if (ranks.empty()) ranks.resize(grades_.size());
                }
        }
        return result;
    }
};

} // namespace chomp_b
