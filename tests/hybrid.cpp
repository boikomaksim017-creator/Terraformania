#include "../src/platform/resources.hpp"
#include "co2.hpp"
int main() {
    assert(mars::loadPlanet());
    mars::testco2::check();
}
