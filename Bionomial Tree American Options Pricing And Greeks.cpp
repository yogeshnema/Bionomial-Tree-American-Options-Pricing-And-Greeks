//CRR Model for American Options Pricing and Greeks Calculation

#include <iostream>
#include <vector>
#include <string_view>
#include <cmath>
#include <algorithm>
#include <format>  
#include <ranges>   

#include <fstream>
#include <iomanip>

struct OptionResult {
    double price;
    double delta;
    double gamma;
    double theta;
};

void exportTreeToDot(
    const std::vector<std::vector<double>>& S,
    const std::vector<std::vector<double>>& Op,
    int n,
    const std::string& filename)
{
    std::ofstream out(filename);

    out << "digraph BinomialTree {\n";
    out << "rankdir=LR;\n";
    out << "node [shape=box, fontname=\"Arial\"];\n";

    for (int j = 0; j <= n; ++j) {
        out << "{ rank=same; ";
        for (int i = 0; i <= j; ++i)
            out << "N_" << i << "_" << j << "; ";
        out << "}\n";

        for (int i = 0; i <= j; ++i) {
            out << "N_" << i << "_" << j
                << " [label=\"S=" << std::fixed << std::setprecision(2) << S[i][j]
                << "\\nOp=" << std::fixed << std::setprecision(2) << Op[i][j]
                << "\"];\n";
        }
    }

    for (int j = 0; j < n; ++j) {
        for (int i = 0; i <= j; ++i) {
            out << "N_" << i << "_" << j << " -> N_" << i << "_" << j + 1
                << " [label=\"up\"];\n";

            out << "N_" << i << "_" << j << " -> N_" << i + 1 << "_" << j + 1
                << " [label=\"down\"];\n";
        }
    }

    out << "}\n";
}

OptionResult Binomial(double Spot, double K, double T, double r, double sigma, int n,
    std::string_view PutCall, std::string_view EuroAmer,
    const std::vector<std::vector<double>>& Dividends) {
    const double dt = T / n;
    const double u = std::exp(sigma * std::sqrt(dt));
    const double d = 1.0 / u;
    const double p = (std::exp(r * dt) - d) / (u - d);
    const double discount = std::exp(-r * dt);

    double divsum = 0.0;
    std::vector<double> Div, Tau, Rate;
    for (const auto& dividend : Dividends) {
        Tau.push_back(dividend[0]);
        Div.push_back(dividend[1]);
        Rate.push_back(dividend[2]);
        divsum += dividend[1] * std::exp(-dividend[2] * dividend[0]);
    }

    std::vector<std::vector<double>> S(n + 1, std::vector<double>(n + 1, 0.0));
    S[0][0] = Spot - divsum;
    for (int j = 0; j <= n; ++j) {
        for (int i = 0; i <= j; ++i) {
            S[i][j] = S[0][0] * std::pow(u, j - i) * std::pow(d, i);
        }
    }

    for (size_t z = 0; z < Div.size(); ++z) {
        for (int j = 1; j <= n; ++j) {
            for (int i = 0; i <= j; ++i) {
                if (Tau[z] >= (j - 1) * dt) {
                    S[i][j] += Div[z] * std::exp(-Rate[z] * (Tau[z] - (j - 1) * dt));
                }
            }
        }
    }

    std::vector<std::vector<double>> Op(n + 1, std::vector<double>(n + 1, 0.0));

    for (int i = 0; i <= n; ++i) {
        Op[i][n] = (PutCall == "Call") ? std::max(S[i][n] - K, 0.0) : std::max(K - S[i][n], 0.0);
    }


    for (int j = n - 1; j >= 0; --j) {
        for (int i = 0; i <= j; ++i) {
            double expected = discount * (p * Op[i][j + 1] + (1 - p) * Op[i + 1][j + 1]);
            double intrinsic = (PutCall == "Call") ? std::max(S[i][j] - K, 0.0) : std::max(K - S[i][j], 0.0);
            Op[i][j] = (EuroAmer == "Amer") ? std::max(intrinsic, expected) : expected;
        }
    }

    if (n <= 6) {
        std::string filename = std::string(PutCall) + "_" + std::string(EuroAmer) + "_tree.dot";
        exportTreeToDot(S, Op, n, filename);
    }
    

    double delta = (Op[0][1] - Op[1][1]) / (S[0][1] - S[1][1]);
    double gamma = ((Op[0][2] - Op[1][2]) / (S[0][2] - S[1][2]) -
        (Op[1][2] - Op[2][2]) / (S[1][2] - S[2][2])) /
        ((S[0][1] - S[1][1]) / 2);
    double theta = (Op[1][2] - Op[0][0]) / (2 * dt);
    return { Op[0][0], delta, gamma, theta };
}


double Vega(double Spot, double K, double T, double r, double sigma, int n,
    std::string_view PutCall, std::string_view EuroAmer,
    const std::vector<std::vector<double>>& Dividends) {
    constexpr double change = 1e-5;
    OptionResult f = Binomial(Spot, K, T, r, sigma, n, PutCall, EuroAmer, Dividends);
    OptionResult fs = Binomial(Spot, K, T, r, sigma + change, n, PutCall, EuroAmer, Dividends);
    return (fs.price - f.price) / change;
}


double Rho(double Spot, double K, double T, double r, double sigma, int n,
    std::string_view PutCall, std::string_view EuroAmer,
    const std::vector<std::vector<double>>& Dividends) {
    constexpr double change = 1e-5;
    OptionResult f = Binomial(Spot, K, T, r, sigma, n, PutCall, EuroAmer, Dividends);
    OptionResult fs = Binomial(Spot, K, T, r + change, sigma, n, PutCall, EuroAmer, Dividends);
    return (fs.price - f.price) / change;
}

int main() {
    constexpr double Spot = 30.0;
    constexpr double K = 30.0;
    constexpr double T = 0.5;
    constexpr double r = 0.04;
    constexpr double sigma = 0.3;
    constexpr int n = 6;
    std::vector<std::vector<double>> Dividends;
    OptionResult callResult = Binomial(Spot, K, T, r, sigma, n, "Call", "Amer", Dividends);
    double callVega = Vega(Spot, K, T, r, sigma, n, "Call", "Amer", Dividends);
    double callRho = Rho(Spot, K, T, r, sigma, n, "Call", "Amer", Dividends);
    OptionResult putResult = Binomial(Spot, K, T, r, sigma, n, "Put", "Amer", Dividends);
    double putVega = Vega(Spot, K, T, r, sigma, n, "Put", "Amer", Dividends);
    double putRho = Rho(Spot, K, T, r, sigma, n, "Put", "Amer", Dividends);
    std::cout << std::format("\n{:<15}: {:.4f}", "American Call Price", callResult.price) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Delta", callResult.delta) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Gamma", callResult.gamma) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Theta", callResult.theta) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Vega", callVega) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Rho", callRho) << "\n\n";
    std::cout << std::format("{:<15}: {:.4f}", "American Put Price", putResult.price) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Delta", putResult.delta) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Gamma", putResult.gamma) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Theta", putResult.theta) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Vega", putVega) << '\n';
    std::cout << std::format("{:<15}: {:.4f}", "Rho", putRho) << '\n';
    return 0;
}