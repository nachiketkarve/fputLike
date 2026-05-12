#include "fputPeriodic.hpp"
#include "nlohmann/json.hpp"

using json = nlohmann::json;

int main(int argc, char *argv[])
{
    int N = 8;
    double E0 = 1;
    int k0 = 1;
    double nonLin = 0.2;
    std::string model = "WIB1";
    double deltaT = 0.01;
    double tmax = 100;

    State x(N, model);
    x.nonLin = nonLin;
    x.initializeNormalMode(E0, k0);
    std::cout << "Initial Energy: " << x.totalEnergy() << "\n";
    for(int i = 0; i < int(tmax/deltaT); i++)
    {
        x.rkn4(deltaT);
    }
    std::cout << "Final Energy: " << x.totalEnergy() << "\n";


}