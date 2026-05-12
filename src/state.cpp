#include "state.hpp"
#include "standards.hpp"

namespace
{
int wrapSite(int i, int N)
{
    const int L = N + 1;
    return (i % L + L) % L;
}
}

State::State(int n, std::string modelName = "alpha") : N(n), q(n + 1), p(n + 1), nonLin(0), model(modelName)
{
    q.setZero();
    p.setZero();
    if (model != "alpha" && model != "beta" && model != "toda" && model != "WIB1" && model != "WIB2")
    {
        throw std::invalid_argument("Invalid Model");
    }
}

State::State(const State &x)
{
    q = x.q;
    p = x.p;
    N = x.N;
    nonLin = x.nonLin;
    model = x.model;
}

// Computes the acceleration at each site on the lattice
void State::eom(Vector &ddq, const Vector &Q)
{
    ddq.setZero();
    if (model == "alpha")
    {
        for (int i = 0; i <= N; i++)
        {
            int i1 = wrapSite(i - 1, N);
            int i2 = wrapSite(i + 1, N);
            ddq(i) = Q(i2) + Q(i1) - 2.0 * Q(i) + nonLin * ((Q(i2) - Q(i)) * (Q(i2) - Q(i)) - (Q(i) - Q(i1)) * (Q(i) - Q(i1)));
        }
    }
    else if (model == "beta")
    {
        for (int i = 0; i <= N; i++)
        {
            int i1 = wrapSite(i - 1, N);
            int i2 = wrapSite(i + 1, N);
            ddq(i) = Q(i2) + Q(i1) - 2.0 * Q(i) + nonLin * ((Q(i2) - Q(i)) * (Q(i2) - Q(i)) * (Q(i2) - Q(i)) - (Q(i) - Q(i1)) * (Q(i) - Q(i1)) * (Q(i) - Q(i1)));
        }
    }
    else if (model == "toda")
    {
        double V0 = 1/(4.0*nonLin*nonLin);
        double lmd0 = 2.0*nonLin;
        for (int i = 0; i <= N; i++)
        {
            int i1 = wrapSite(i - 1, N);
            int i2 = wrapSite(i + 1, N);
            ddq(i) = V0*lmd0*std::exp(lmd0*(Q(i2)-Q(i))) - V0*lmd0*std::exp(lmd0*(Q(i)-Q(i1)));
        }
    }
    else if (model == "WIB1")
    {
        for (int i = 0; i <= N; i++)
        {
            int i1 = wrapSite(i - 1, N);
            int i2 = wrapSite(i + 1, N);
            ddq(i) = Q(i2) + Q(i1) - 2.0 * Q(i);

            int im1 = wrapSite(i - 1, N);
            int im2 = wrapSite(i - 2, N);
            int ip1 = wrapSite(i + 1, N);
            int ip2 = wrapSite(i + 2, N);
            ddq(i) = ddq(i) + nonLin * (6.0*Q(i)*Q(i) - 4.0*Q(i)*Q(im1) - 2.0*Q(i)*Q(im2) - 4.0*Q(i)*Q(ip1) - 2.0*Q(i)*Q(ip2) - 2.0*Q(im1)*Q(im1) + 4.0*Q(im1)*Q(im2) + 4.0*Q(im1)*Q(ip1) - Q(im2)*Q(im2) - 2.0*Q(ip1)*Q(ip1) + 4.0*Q(ip1)*Q(ip2) - Q(ip2)*Q(ip2));
        }
    }
    else if (model == "WIB2")
    {
        for (int i = 0; i <= N; i++)
        {
            int i1 = wrapSite(i - 1, N);
            int i2 = wrapSite(i + 1, N);
            ddq(i) = Q(i2) + Q(i1) - 2.0 * Q(i);

            int im1 = wrapSite(i - 1, N);
            int im2 = wrapSite(i - 2, N);
            int ip1 = wrapSite(i + 1, N);
            int ip2 = wrapSite(i + 2, N);
            ddq(i) = ddq(i) + nonLin * ((Q(ip1)-Q(i)) * (Q(ip1)-Q(i)) - (Q(i)-Q(im1)) * (Q(i)-Q(im1)) + 1.0/8.0 * (Q(i) - Q(im2)) * (Q(i) - Q(im2)) - 1.0/8.0 * (Q(ip2) - Q(i)) * (Q(ip2) - Q(i)));
        }
    }
}


// Computes the total energy of the system
double State::totalEnergy()
{
    double Energy = 0.0;
    if (model == "alpha")
    {
        for (int i = 0; i < N + 1; i++)
        {
            int i2 = wrapSite(i + 1, N);
            double bond = q(i2) - q(i);
            Energy = Energy + 0.5 * p(i) * p(i);
            Energy = Energy + 0.5 * bond * bond + nonLin / 3.0 * bond * bond * bond;
            
        }
    }
    else if (model == "beta")
    {
        for (int i = 0; i < N + 1; i++)
        {
            int i2 = wrapSite(i + 1, N);
            double bond = q(i2) - q(i);
            Energy = Energy + 0.5 * p(i) * p(i);
            Energy = Energy + 0.5 * bond * bond + nonLin / 4.0 * bond * bond * bond * bond;
            
        }
    }

    else if (model == "toda")
    {
        double V0 = 1/(4.0*nonLin*nonLin);
        double lmd0 = 2.0*nonLin;
        for (int i = 0; i < N + 1; i++)
        {
            int i2 = wrapSite(i + 1, N);
            double bond = q(i2) - q(i);
            Energy = Energy + 0.5 * pow(p(i), 2);
            Energy = Energy + V0*(std::exp(lmd0*bond) - 1.0 - lmd0*bond);
        }
    }

    else if (model == "WIB1")
    {
        for (int i = 0; i < N + 1; i++)
        {
            int i2 = wrapSite(i + 1, N);
            double bond = q(i2) - q(i);
            Energy = Energy + 0.5 * p(i) * p(i);
            Energy = Energy + 0.5 * bond * bond;

            int ip1 = wrapSite(i + 1, N);
            int ip2 = wrapSite(i + 2, N);

            Energy = Energy + nonLin / 3.0 * (q(i) + q(ip1) - 2.0*q(ip2)) * (q(ip1) + q(ip2) - 2.0*q(i)) * (q(ip2) + q(i) - 2.0*q(ip1));
        }
    }

    else if (model == "WIB2")
    {
        for (int i = 0; i < N + 1; i++)
        {
            int i2 = wrapSite(i + 1, N);
            double bond = q(i2) - q(i);
            Energy = Energy + 0.5 * p(i) * p(i);
            Energy = Energy + 0.5 * bond * bond;

            int ip1 = wrapSite(i + 1, N);
            int ip2 = wrapSite(i + 2, N);

            Energy = Energy + nonLin / 3.0 * (q(ip1)-q(i)) * (q(ip1)-q(i)) * (q(ip1)-q(i)) - nonLin / 24.0 * (q(ip2) - q(i)) * (q(ip2) - q(i)) * (q(ip2) - q(i));
        }
    }

    return Energy;
};

// Computes the interaction potential relevant to the AGP of the system
double State::interactionPotential()
{

    double Energy = 0.0;
    if (model == "alpha")
    {
        for (int i = 0; i < N + 1; i++)
        {
            int i2 = wrapSite(i + 1, N);
            double bond = q(i2) - q(i);
            Energy = Energy + 1.0 / 3.0 * bond * bond * bond;
        }
    }
    else if (model == "beta")
    {
        for (int i = 0; i < N + 1; i++)
        {
            int i2 = wrapSite(i + 1, N);
            double bond = q(i2) - q(i);
            Energy = Energy + 1.0 / 4.0 * bond * bond * bond * bond;
        }
    }

    else if (model == "toda")
    {
        double V0 = 1/(4.0*nonLin*nonLin);
        double lmd0 = 2.0*nonLin;
        for (int i = 0; i < N + 1; i++)
        {
            int i2 = wrapSite(i + 1, N);
            double bond = q(i2) - q(i);
            Energy = Energy + 1.0/(2.0*nonLin*nonLin*nonLin) * (1.0 - std::exp(lmd0*bond)) + bond/(2.0*nonLin*nonLin) * (1.0 + std::exp(lmd0*bond));
        }
    }
    else if (model == "WIB1")
    {
        for (int i = 0; i < N + 1; i++)
        {
            int ip1 = wrapSite(i + 1, N);
            int ip2 = wrapSite(i + 2, N);

            Energy = Energy + 1.0 / 3.0 * (q(i) + q(ip1) - 2.0*q(ip2)) * (q(ip1) + q(ip2) - 2.0*q(i)) * (q(ip2) + q(i) - 2.0*q(ip1));
        }
    }

    else if (model == "WIB2")
    {
        for (int i = 0; i < N + 1; i++)
        {
            int ip1 = wrapSite(i + 1, N);
            int ip2 = wrapSite(i + 2, N);

            Energy = Energy + 1.0 / 3.0 * (q(ip1)-q(i)) * (q(ip1)-q(i)) * (q(ip1)-q(i)) - 1.0 / 24.0 * (q(ip2) - q(i)) * (q(ip2) - q(i)) * (q(ip2) - q(i));
        }
    }

    return Energy;
};

// Integrates the equations of motion over one time step using the leap frog integrator
void State::leapFrog(double deltaT)
{
    Vector a1(N + 1);
    Vector a2(N + 1);
    eom(a1,q);
    q = q + deltaT*p + 0.5*deltaT*deltaT*a1;
    eom(a2,q);
    p = p + 0.5*deltaT*(a1 + a2);
}

// Integrates the equations of motion over one time step using the 4th order symplectic Runge-Kutta integrator
void State::rkn4(double deltaT)
{
    Vector pPrev(N + 1);
    Vector EOM1(N + 1);
    Vector EOM2(N + 1);
    Vector EOM3(N + 1);
    Vector EOM4(N + 1);
    Vector EOM5(N + 1);

    Vector Q1(N + 1);
    Vector Q2(N + 1);
    Vector Q3(N + 1);
    Vector Q4(N + 1);
    Vector Q5(N + 1);

    Q1 = q + deltaT * g1 * p;
    eom(EOM1, Q1);
    Q2 = q + deltaT * g2 * p + pow(deltaT, 2) * a21 * EOM1;
    eom(EOM2, Q2);
    Q3 = q + deltaT * g3 * p + pow(deltaT, 2) * a31 * EOM1 + pow(deltaT, 2) * a32 * EOM2;
    eom(EOM3, Q3);
    Q4 = q + deltaT * g4 * p + pow(deltaT, 2) * a41 * EOM1 + pow(deltaT, 2) * a42 * EOM2 + pow(deltaT, 2) * a43 * EOM3;
    eom(EOM4, Q4);
    Q5 = q + deltaT * g5 * p + pow(deltaT, 2) * a51 * EOM1 + pow(deltaT, 2) * a52 * EOM2 + pow(deltaT, 2) * a53 * EOM3 + pow(deltaT, 2) * a54 * EOM4;
    eom(EOM5, Q5);

    pPrev = p;
    p = p + deltaT * b1 * EOM1 + +deltaT * b2 * EOM2 + deltaT * b3 * EOM3 + deltaT * b4 * EOM4 + deltaT * b5 * EOM5;
    q = q + deltaT * pPrev + pow(deltaT, 2) * B1 * EOM1 + pow(deltaT, 2) * B2 * EOM2 + pow(deltaT, 2) * B3 * EOM3 + pow(deltaT, 2) * B4 * EOM4 + pow(deltaT, 2) * B5 * EOM5;
};

// Integrates the equations of motion over one time step using the 4th order symplectic Runge-Kutta integrator
void State::rkn6(double deltaT)
{
    Vector pPrev(N + 1);
    Vector EOM1(N + 1);
    Vector EOM2(N + 1);
    Vector EOM3(N + 1);
    Vector EOM4(N + 1);
    Vector EOM5(N + 1);
    Vector EOM6(N + 1);
    Vector EOM7(N + 1);

    Vector Q1(N + 1);
    Vector Q2(N + 1);
    Vector Q3(N + 1);
    Vector Q4(N + 1);
    Vector Q5(N + 1);
    Vector Q6(N + 1);
    Vector Q7(N + 1);

    Q1 = q + deltaT * g61 * p;
    eom(EOM1, Q1);
    Q2 = q + deltaT * g62 * p + pow(deltaT, 2) * a621 * EOM1;
    eom(EOM2, Q2);
    Q3 = q + deltaT * g63 * p + pow(deltaT, 2) * a631 * EOM1 + pow(deltaT, 2) * a632 * EOM2;
    eom(EOM3, Q3);
    Q4 = q + deltaT * g64 * p + pow(deltaT, 2) * a641 * EOM1 + pow(deltaT, 2) * a642 * EOM2 + pow(deltaT, 2) * a643 * EOM3;
    eom(EOM4, Q4);
    Q5 = q + deltaT * g65 * p + pow(deltaT, 2) * a651 * EOM1 + pow(deltaT, 2) * a652 * EOM2 + pow(deltaT, 2) * a653 * EOM3 + pow(deltaT, 2) * a654 * EOM4;
    eom(EOM5, Q5);
    Q6 = q + deltaT * g66 * p + pow(deltaT, 2) * a661 * EOM1 + pow(deltaT, 2) * a662 * EOM2 + pow(deltaT, 2) * a663 * EOM3 + pow(deltaT, 2) * a664 * EOM4 + pow(deltaT, 2) * a665 * EOM5;
    eom(EOM6, Q6);
    Q7 = q + deltaT * g67 * p + pow(deltaT, 2) * a671 * EOM1 + pow(deltaT, 2) * a672 * EOM2 + pow(deltaT, 2) * a673 * EOM3 + pow(deltaT, 2) * a674 * EOM4 + pow(deltaT, 2) * a675 * EOM5 + pow(deltaT, 2) * a676 * EOM6;
    eom(EOM7, Q7);

    pPrev = p;
    p = p + deltaT * b61 * EOM1 + +deltaT * b62 * EOM2 + deltaT * b63 * EOM3 + deltaT * b64 * EOM4 + deltaT * b65 * EOM5 + deltaT * b66 * EOM6 + deltaT * b67 * EOM7;
    q = q + deltaT * pPrev + pow(deltaT, 2) * B61 * EOM1 + pow(deltaT, 2) * B62 * EOM2 + pow(deltaT, 2) * B63 * EOM3 + pow(deltaT, 2) * B64 * EOM4 + pow(deltaT, 2) * B65 * EOM5 + pow(deltaT, 2) * B66 * EOM6 + pow(deltaT, 2) * B67 * EOM7;
};

// Evolve the system over a given period of time
void State::Evolve(double tmax, double deltaT, std::string integrator = "rk4")
{
    for (int i = 0; i < int(tmax / deltaT); i++)
    {
        if (integrator == "leapFrog")
        {
            leapFrog(deltaT);
        } else if (integrator == "rk6")
        {
            rkn6(deltaT);
        } else 
        {
            rkn4(deltaT);
        }
    }
};

// Initializes the system into a single normal mode with a given energy
void State::initializeNormalMode(double Energy, int mode)
{
    if (mode <= 0 || mode > N)
    {
        throw std::invalid_argument("Invalid periodic mode");
    }

    double amplitude = sqrt(Energy) / freq(mode, N);
    double norm = sqrt(double(N + 1));
    p.setZero();
    q.setZero();

    for (int i = 0; i <= N; i++)
    {
        q(i) = 2.0 * amplitude * std::cos(2.0 * pi * double(mode) * double(i) / double(N + 1)) / norm;
    }
};
