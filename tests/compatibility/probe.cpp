#include <cassert>
#include <iostream>
#include <vector>
#include "chomp_b/Grading.h"
#include "chomp/CubicalComplex.h"
#include "chomp/BitmapSubcomplex.h"
#include "chomp/Generators.h"
#include "database/RelativeShiftClass.h"

using namespace chomp;
void report(const char* name, Complex& c) {
    auto generators = MorseGenerators(c);
    std::cout << name << " ";
    for (const auto& g : generators) {
        std::cout << g.size() << " ";
        for (const auto& item : g)
            assert(simplify(c.boundary(item.first))().empty());
    }
    std::cout << "\n";
}
int main() {
    CubicalComplex ring;
    ring.initialize({3,3});
    for (int y = 0; y < 3; ++y)
        for (int x = 0; x < 3; ++x)
            if (x != 1 || y != 1) ring.addFullCube({unsigned(x),unsigned(y)});
    ring.finalize();
    report("ring", ring);
    // CHomP indexes each degree separately. Concatenate degrees for the
    // face-before-coface order required by extend_minimum.
    const Index first[] = {0, ring.size(0), ring.size(0) + ring.size(1)};
    std::vector<int> top_grades;
    for (Index i = 0; i < ring.size(2); ++i) {
        auto pos = ring.addressToCube(ring.indexToCell(i, 2));
        top_grades.push_back((5 * (pos[0] + 3 * pos[1]) + 2) % 9);
    }
    auto grades = chomp_b::extend_minimum(
        ring.size(), top_grades, [&](Index cell, auto visit) {
            int d = cell < first[1] ? 0 : 1;
            auto cofaces = ring.coboundary(cell - first[d], d);
            for (const auto& term : cofaces())
                visit(first[d + 1] + term.index());
        });
    for (int d=0; d<=2; ++d) {
        for (Index i=0; i<ring.size(d); ++i) {
            auto a=ring.indexToCell(i,d);
            auto pos=ring.addressToCube(a);
            std::cout<<"cell "<<a<<" "<<pos[0]<<" "<<pos[1]<<" "<<(a&3)<<" "<<d<<" "<<grades[first[d] + i];
            auto bd=ring.boundary(i,d);
            assert(simplify(ring.boundary(bd))().empty());
            for (const auto& term : bd())
                std::cout<<" "<<ring.indexToCell(term.index(),d-1)<<" "<<term.coef().balanced_value();
            std::cout<<"\n";
        }
    }
    // Reflect the closed ring in x = 3/2. A cell extending in x reverses orientation.
    using namespace relative_shift_class;
    GradedSparseEntries boundary(3), reflection(3), identity(3);
    for (int d = 0; d <= 2; ++d) {
        for (Index i = 0; i < ring.size(d); ++i) {
            auto address = ring.indexToCell(i,d);
            auto pos = ring.addressToCube(address);
            auto shape = address & 3;
            pos[0] = 3 - pos[0] - (shape & 1);
            auto image = ring.cellToIndex(ring.cubeToAddress(pos) | shape, d);
            assert(image < ring.size(d));
            reflection[d].emplace_back(image, i, shape & 1 ? -1 : 1);
            identity[d].emplace_back(i, i, 1);
            auto bd = ring.boundary(i,d);
            for (const auto& term : bd())
                boundary[d].emplace_back(term.index(), i, term.coef().balanced_value());
        }
    }
    for (const auto& map : {identity, reflection}) {
        auto result = ComputeRelativeShiftClass(
            {ring.size(0), ring.size(1), ring.size(2)}, boundary, map);
        std::cout << "H1 " << result.induced_maps[1][0][0] << " " << result.shift_class[1] << "\n";
    }
    CubicalComplex square;
    square.initialize({1,1});
    square.addFullCube({0,0});
    square.finalize();
    BitmapSubcomplex relative(square,true);
    for(int d=0;d<2;++d)
        for(Index i=0;i<square.size(d);++i) relative.erase(i,d);
    relative.finalize();
    report("relative_square",relative);

    CubicalComplex periodic;
    periodic.initialize({2,2},{true,true});
    for(unsigned x=0;x<2;++x)
        for(unsigned y=0;y<2;++y) periodic.addFullCube({x,y});
    periodic.finalize();
    auto edge=periodic.cellToIndex(periodic.cubeToAddress({1,0})|1,1);
    auto bd=periodic.boundary(edge,1);
    std::cout<<"periodic_edge";
    for(const auto& term : bd()) {
        auto pos=periodic.addressToCube(periodic.indexToCell(term.index(),0));
        std::cout<<" "<<pos[0]<<" "<<pos[1]<<" "<<term.coef().balanced_value();
    }
    std::cout<<"\n";
    report("torus",periodic);
}
