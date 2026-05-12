#include "fputPeriodic.hpp"
#include "nlohmann/json.hpp"
#include <random>

using json = nlohmann::json;

int main(int argc, char *argv[])
{
    int N = 8;
    double E0 = 1;
    int k0 = 1;
    double nonLin = 0.0;
    int seed = 1;

    if (argc != 7)
    {
        std::cout << argc << "\n";
        return -1;
    }

    N = int(std::atof(argv[1]));
    E0 = std::atof(argv[2]);
    k0 = std::atof(argv[3]);
    double nonLinNum = std::atof(argv[4]);
    double nonLinDen = std::atof(argv[5]);
    seed = int(std::atof(argv[6]));
    nonLin = nonLinNum/nonLinDen;

    std::mt19937                        generator(seed);
    std::uniform_real_distribution<double>  distr(0,2.0*pi);
    
    std::ifstream dataFile("_params.json");
    json initData = json::parse(dataFile);

    std::string model = initData["model"];
    double deltaT = initData["deltaT"];
    double tmax = initData["tmax"];
    int dataPoints = initData["dataPoints"];
    std::string integrator = initData["integrator"];
    std::string saveFolder = initData["saveFolder"];
    int averages = initData["averages"];

    int iStep = int(tmax/(deltaT*dataPoints));

    std::string FileName;

    if (model == "alpha")
    {
        FileName = "alphaInit-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-A" + std::to_string(nonLin) + ".csv";
    } else if (model == "toda")
    {
        FileName = "todaInit-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-A" + std::to_string(nonLin) + ".csv";
    } else if (model == "beta")
    {
        FileName = "betaInit-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-B" + std::to_string(nonLin) + ".csv";
    } else if (model == "WIB1")
    {
        FileName = "WIB1Init-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-L" + std::to_string(nonLin) + ".csv";
    } else if (model == "WIB2")
    {
        FileName = "WIB2Init-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-L" + std::to_string(nonLin) + ".csv";
    }

    FileName = saveFolder + FileName;

    std::ofstream file;
    file.open(FileName);
    file << std::setprecision(15);
    file << "Time" << "," << "AGPnorm" << "," << "Energy";

    Vector dHIntArray(int(tmax/deltaT));
    Vector timeArray(int(tmax/deltaT));
    Vector AGPnorm(int(tmax/deltaT));
    Vector AGP(int(tmax/deltaT));
    Vector En(int(tmax/deltaT));

    AGPnorm.setZero();
    En.setZero();

    for (int average = 0; average < averages; average++)
    {
        State x(N, model);
        x.nonLin = nonLin;

        double theta = distr(generator);

        double Qk0 = std::sqrt(E0)*std::cos(theta)/freq(k0,N);
        double Pk0 = std::sqrt(E0)*std::sin(theta);
        
        x.q.setZero();
        x.p.setZero();
        for(int i = 0; i < N+1; i++)
        {
            x.q(i) = 2.0 * Qk0 * std::cos(2.0 * pi * double(k0) * double(i) / double(N + 1)) / sqrt(double(N + 1));
            x.p(i) = 2.0 * Pk0 * std::cos(2.0 * pi * double(k0) * double(i) / double(N + 1)) / sqrt(double(N + 1));
        }

        double currT = 0;
        double dHInt = 0;
        double dH = 0;
        double dHPrev = 0;

        double sumX = 0;
        double sumY = 0;
        double sumX2 = 0;
        double sumXY = 0;
        double slope = 0;

        for (int i = 0; i < int(tmax/deltaT); i++)
        {
            dH = x.interactionPotential();
            dHInt = dHInt + 0.5*deltaT*(dH+dHPrev);
            dHPrev = dH;
            dHIntArray(i) = dHInt;
            timeArray(i) = currT;

            sumX = sumX + currT;
            sumX2 = sumX2 + currT*currT;
            sumY = sumY + dHInt;
            sumXY = sumXY + currT*dHInt;
            if (i > 0)
            {
                slope = ((i+1)*sumXY - sumX*sumY)/((i+1)*sumX2 - sumX*sumX);
            }

            if (i % iStep == 0)
            {
                double AGPmean = 0;
                double AGP2mean = 0;
                int count = 0;
                for (int j = 0; j < i+1; j = j + iStep)
                {
                    count = count + 1;
                }

                for (int j = 0; j < i+1; j = j + iStep)
                {
                    AGP(j) = -dHIntArray(j) + timeArray(j)*slope;
                    AGPmean = AGPmean + AGP(j)/double(int(i/iStep + 1));
                    AGP2mean = AGP2mean + AGP(j)*AGP(j)/double(int(i/iStep + 1));
                }

                AGPnorm(i) = AGPnorm(i) + (AGP2mean - AGPmean * AGPmean)/averages;
                En(i) = En(i) + x.totalEnergy()/averages;

            }
            if (integrator == "leapFrog")
            {
                x.leapFrog(deltaT);
            } else if (integrator == "rk4")
            {
                x.rkn4(deltaT);
            } else if (integrator == "rk6")
            {
                x.rkn6(deltaT);
            }
            currT = currT + deltaT;
        }
    }

    for (int i = 0; i < int(tmax/deltaT); i = i + iStep)
    {
        file << "\n" << timeArray(i) << "," << AGPnorm(i) << "," << En(i);
    }

    file.close();
    // return 1;
}