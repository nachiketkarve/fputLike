#include "fputPeriodic.hpp"
#include "nlohmann/json.hpp"
#include <random>
#include <unsupported/Eigen/FFT>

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
        FileName = saveFolder + "alphaSpecFn-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-A" + std::to_string(nonLin) + ".csv";
    } else if (model == "toda")
    {
        FileName = saveFolder + "todaSpecFn-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-A" + std::to_string(nonLin) + ".csv";
    } else if (model == "beta")
    {
        FileName = saveFolder + "betaSpecFn-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-B" + std::to_string(nonLin) + ".csv";
    } else if (model == "WIB1")
    {
        FileName = saveFolder + "WIB1SpecFn-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-L" + std::to_string(nonLin) + ".csv";
    } else if (model == "WIB2")
    {
        FileName = saveFolder + "WIB2SpecFn-N" + std::to_string(N) + "-K" + std::to_string(int(k0)) + "-E" + std::to_string(E0) + "-L" + std::to_string(nonLin) + ".csv";
    }

    std::ofstream file;
    file.open(FileName);
    file << std::setprecision(15);
    file << "Frequency" << "," << "Spectral Function";

    Vector dH(int(tmax/deltaT));
    Eigen::VectorXcd dhFT(int(tmax/deltaT));
    Vector specFn(int(tmax/deltaT));
    Vector t(int(tmax/deltaT));

    dH.setZero();
    dhFT.setZero();
    specFn.setZero();
    t.setZero();

    for (int average = 0; average < averages; average++)
    {
        dhFT.setZero();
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

        for (int i = 0; i < int(tmax/deltaT); i++)
        {
            dH(i) = x.interactionPotential();
            t(i) = currT;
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

        dH = dH.array() - dH.mean();

        Eigen::FFT<double> fft;
        fft.fwd(dhFT, dH);

        specFn = specFn + 0.5 * dhFT.cwiseAbs2()/averages;
    }

    Vector freqs(int(tmax/deltaT));
    for (int i = 0; i < int(tmax/deltaT); i++)
    {
        freqs(i) = 2.0*pi*double(i)/tmax;
    }

    for (int i = 0; i < int(tmax/(2.0*deltaT)); i = i + iStep)
    {
        file << "\n" << freqs(i) << "," << specFn(i);
    }

    file.close();

    // return 1;
}