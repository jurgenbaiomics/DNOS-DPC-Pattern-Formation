#include <cmath>
#include <iostream>
#include <fstream>
#include <vector>

void calculate_eigenvalues(double a, double b, double c, double d, double D_u, double D_v, const std::vector<double>& k_range,
                           std::vector<double>& lambda1, std::vector<double>& lambda2, std::vector<double>& eig_discriminant) {
    for (size_t i = 0; i < k_range.size(); ++i) {
        double k = k_range[i];
        double eig_sum = a + d - D_u * k * k - D_v * k * k;
        double eig_product = a * d - b * c - D_u * D_v * k * k * k * k + (a * D_v + d * D_u) * k * k;
        double eig_disc = eig_sum * eig_sum - 4 * eig_product;

        if (eig_disc < 0) {
            eig_disc = 0;  // Set negative discriminants to 0 to avoid complex eigenvalues
        }

        lambda1[i] = (eig_sum - std::sqrt(eig_disc)) / 2;
        lambda2[i] = (eig_sum + std::sqrt(eig_disc)) / 2;
        eig_discriminant[i] = eig_disc;
    }
}

int main() {
    const int num_D_values = 50;
    const int num_k_values = 100;
    const int num_param_values = 20;

    std::vector<double> D_u_values(num_D_values);
    std::vector<double> D_v_values(num_D_values);
    std::vector<double> k_range(num_k_values);

    for (int i = 0; i < num_D_values; ++i) {
        D_u_values[i] = 0.001 - 0.00099 * i / (num_D_values - 1);
        D_v_values[i] = 0.001 - 0.00099 * i / (num_D_values - 1);
        //std::cout <<  D_u_values[i] << "," <<  D_v_values[i] << std::endl;

    }

    for (int i = 0; i < num_k_values; ++i) {
        k_range[i] = 1000.0 * i / (num_k_values - 1);
        //std::cout << k_range[i] << std::endl;
    }

    std::vector<double> param_range(num_param_values);
    for (int i = 0; i < num_param_values; ++i) {
        param_range[i] = -2.0 + 4.0 * i / (num_param_values - 1);
        //std::cout <<  param_range[i] << std::endl;

    }

    std::vector<std::vector<int>> stable_count(num_D_values, std::vector<int>(num_D_values, 0));
    std::vector<std::vector<int>> unstable_count(num_D_values, std::vector<int>(num_D_values, 0));
    std::vector<std::vector<int>> saddle_count(num_D_values, std::vector<int>(num_D_values, 0));
    std::vector<std::vector<int>> bifurcation_count(num_D_values, std::vector<int>(num_D_values, 0));
    std::vector<std::vector<int>> hopf_count(num_D_values, std::vector<int>(num_D_values, 0));
    std::vector<std::vector<int>> transcritical_count(num_D_values, std::vector<int>(num_D_values, 0));
    std::vector<std::vector<int>> pitchfork_count(num_D_values, std::vector<int>(num_D_values, 0));

    std::vector<double> lambda1(num_k_values), lambda2(num_k_values), eig_discriminant(num_k_values);

    for (int i = 0; i < num_D_values; ++i) {
    for (int j = 0; j < num_D_values; ++j) {
        double D_u = D_u_values[i];
        double D_v = D_v_values[j];

        for (double a : param_range) {
            for (double b : param_range) {
                for (double c : param_range) {
                    for (double d : param_range) {
                        calculate_eigenvalues(a, b, c, d, D_u, D_v, k_range, lambda1, lambda2, eig_discriminant);
                        for (size_t k = 0; k < num_k_values; ++k) {
                            if (lambda1[k] < 0 && lambda2[k] < 0) {
                                ++stable_count[i][j];
                            }
                            if (lambda1[k] > 0 && lambda2[k] > 0) {
                                ++unstable_count[i][j];
                            }
                            if ((lambda1[k] > 0 && lambda2[k] < 0) || (lambda1[k] < 0 && lambda2[k] > 0)) {
                                ++saddle_count[i][j];
                            }
                            if (lambda1[k] == 0 || lambda2[k] == 0) {
                                ++bifurcation_count[i][j];
                            }
                            // Transcritical bifurcation: one eigenvalue equals zero
                            if (lambda1[k] == 0 || lambda2[k] == 0) {
                                ++transcritical_count[i][j];
                            }
                            // Pitchfork bifurcation: two eigenvalues equal zero
                            if (lambda1[k] == 0 && lambda2[k] == 0) {
                                ++pitchfork_count[i][j];
                            }
                            if (eig_discriminant[k] == 0) {
                                ++hopf_count[i][j];
                            }
                        }
                    }
                }
            }
        }
    }
}

std::ofstream stable_file("stable_count.txt"), unstable_file("unstable_count.txt"), saddle_file("saddle_count.txt"), bifurcation_file("bifurcation_count.txt"), transcritical_file("transcritical_count.txt"), pitchfork_file("pitchfork_count.txt"), hopf_file("hopf_count.txt");

for (int i = 0; i < num_D_values; ++i) {
    for (int j = 0; j < num_D_values; ++j) {
        stable_file << stable_count[i][j] << " ";
        unstable_file << unstable_count[i][j] << " ";
        saddle_file << saddle_count[i][j] << " ";
        bifurcation_file << bifurcation_count[i][j] << " ";
        transcritical_file << transcritical_count[i][j] << " ";
        pitchfork_file << pitchfork_count[i][j] << " ";
        hopf_file << hopf_count[i][j] << " ";
    }

    stable_file << std::endl;
    unstable_file << std::endl;
    saddle_file << std::endl;
    bifurcation_file << std::endl;
    transcritical_file << std::endl;
    pitchfork_file << std::endl;
    hopf_file << std::endl;
}

return 0;
}
