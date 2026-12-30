#include <iostream>
#include <vector>
#include <set>
#include <random>
#include <filesystem>
#include <fstream>
#include <tuple>
#include <algorithm>

int getDistinctCount(const std::vector<std::vector<double>>& matrix, int precision = 4) {
    std::set<double> uniqueValues;  // Using a set to store unique values

    for (const auto& row : matrix) {
        for (const double& val : row) {
            double roundedVal = std::round(val * std::pow(10, precision)) / std::pow(10, precision);
            uniqueValues.insert(roundedVal);
        }
    }

    return uniqueValues.size();  // Return the number of unique values
}

std::vector<double> generate_distinct_random_numbers(int n) {
    std::set<double> distinct_numbers;
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0.0, 1.0);

    while (distinct_numbers.size() < n) {
        distinct_numbers.insert(dis(gen));
    }
    return std::vector<double>(distinct_numbers.begin(), distinct_numbers.end());
}

std::vector<std::vector<double>> NormalizeData(const std::vector<std::vector<double>>& data) {
    double min_val = std::numeric_limits<double>::max();
    double max_val = std::numeric_limits<double>::lowest();

    // Find the min and max values in the data matrix
    for (const auto& row : data) {
        for (const auto& value : row) {
            min_val = std::min(min_val, value);
            max_val = std::max(max_val, value);
        }
    }

    std::vector<std::vector<double>> normalized_data = data;  // Create a copy

    // Normalize the data
    if (max_val - min_val != 0.0) {
        for (auto& row : normalized_data) {
            for (auto& value : row) {
                value = (value - min_val) / (max_val - min_val);
            }
        }
    }

    return normalized_data;
}

double hill(double X, double X0, double l, int n) {
    double H1 = std::pow(X, n) / (std::pow(X0, n) + std::pow(X, n));
    double H2 = std::pow(X0, n) / (std::pow(X, n) + std::pow(X0, n));
    return H2 + l * H1;
}

void do_timestep(std::vector<std::vector<double>>& u0,
                 std::vector<std::vector<double>>& u,
                 std::vector<std::vector<double>>& v0,
                 std::vector<std::vector<double>>& v,
                 double nAtoB, double nBtoA, double A0B, double B0A,
                 double gamma_A,double gamma_B,double g_A,double g_B,
                 double lambda_AtoB, double lambda_BtoA,
                 double D, double dt, double dx2, double dy2)
{

    // Define the parameter ranges
    // nAtoB = 6;
    // nBtoA = 6;
    // A0B = 2;
    // B0A = 2;
    // double gamma_A =  0.65;
    // double gamma_B =  0.65;
    // double g_A =  12;
    // double g_B =  12;

    // std::cout << std::to_string(gamma_A) << ";" << std::to_string(gamma_B) << std::endl;
    // std::cout << std::to_string(g_A) << ";" << std::to_string(g_B) << std::endl;

    // Ensure matrices have consistent dimensions
    size_t rows = u0.size();
    size_t cols = (rows > 0) ? u0[0].size() : 0;

    // Extract submatrices X0_u and X0_v
    std::vector<std::vector<double>> X0_u(rows - 2, std::vector<double>(cols - 2, 0.0));
    std::vector<std::vector<double>> X0_v(rows - 2, std::vector<double>(cols - 2, 0.0));

    for (size_t i = 1; i < rows - 1; ++i) {
        for (size_t j = 1; j < cols - 1; ++j) {
            X0_u[i - 1][j - 1] = u0[i][j];
            X0_v[i - 1][j - 1] = v0[i][j];
        }
    }

    // Calculations for dXdt
    std::vector<std::vector<double>> dXdt_u(rows - 2, std::vector<double>(cols - 2, 0.0));
    std::vector<std::vector<double>> dXdt_v(rows - 2, std::vector<double>(cols - 2, 0.0));

    for (size_t i = 0; i < rows - 2; ++i) {
        for (size_t j = 0; j < cols - 2; ++j) {
          dXdt_u[i][j] = g_A * hill(X0_v[i][j], B0A, lambda_BtoA, nBtoA) - gamma_A * X0_u[i][j];
          dXdt_v[i][j] = g_B * hill(X0_u[i][j], A0B, lambda_AtoB, nAtoB) - gamma_B * X0_v[i][j];
        }
    }

    // Update u and v matrices
    for (size_t i = 1; i < rows - 1; ++i) {
        for (size_t j = 1; j < cols - 1; ++j) {
            u[i][j] += D * dt *
                ((u0[i + 1][j] - 2 * X0_u[i - 1][j - 1] + u0[i - 1][j]) / dx2 +
                 (u0[i][j + 1] - 2 * X0_u[i - 1][j - 1] + u0[i][j - 1]) / dy2) +
                dt * dXdt_u[i - 1][j - 1];

            v[i][j] += D * dt *
                ((v0[i + 1][j] - 2 * X0_v[i - 1][j - 1] + v0[i - 1][j]) / dx2 +
                 (v0[i][j + 1] - 2 * X0_v[i - 1][j - 1] + v0[i][j - 1]) / dy2) +
                dt * dXdt_v[i - 1][j - 1];
        }
    }

    // Boundary conditions
    for (size_t i = 0; i < cols; ++i) {
        u[0][i] = u[1][i];
        u[rows - 1][i] = u[rows - 2][i];
        v[0][i] = v[1][i];
        v[rows - 1][i] = v[rows - 2][i];
    }

    for (size_t i = 0; i < rows; ++i) {
        u[i][0] = u[i][1];
        u[i][cols - 1] = u[i][cols - 2];
        v[i][0] = v[i][1];
        v[i][cols - 1] = v[i][cols - 2];
    }

    // Copy updated matrices back to u0 and v0
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < cols; ++j) {
            u0[i][j] = u[i][j];
            v0[i][j] = v[i][j];
        }
    }
}

// ************************************************************
// gcc Toggle_switch_with_2D_diffusion.cpp -lstdc++ -o Toggle_switch_with_2D_diffusion.exe
//
//.\Toggle_switch_with_2D_diffusion.exe
//
// ************************************************************

int main() {
    // fold change
    double lambda_AtoB = 0.1;
    double lambda_BtoA = 0.1;

    // dimensions in mm
    double w = 5.0;
    double h = 5.0;

    // intervals in x-, y- directions, mm
    double dx = 0.1;
    double dy = 0.1;

    // Diffusivity
    double D = 0.001;

    // Number of timesteps
    double dt = 0.1;
    int nsteps = 500;

    int u_initial = 100;
    int v_initial = 100;
    int nx = static_cast<int>(w / dx);
    int ny = static_cast<int>(h / dy);
    double dx2 = dx * dx;
    double dy2 = dy * dy;

    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> dis(0.0, 1.0);
    std::uniform_real_distribution<> dis_g(1.0, 50.0);

    // Setting up the ranges
    std::vector<double> nAtoB_values;
    for (double i = 1; i < 7; i += 0.25) {
        nAtoB_values.push_back(i);
    }
    std::vector<double> nBtoA_values;
    for (double i = 1; i < 7; i += 0.25) {
        nBtoA_values.push_back(i);
    }

    std::vector<double> A0B_values;
    for (double i = 1.0; i < 10; i += 1) {
        A0B_values.push_back(i);
    }
    std::vector<double> B0A_values;
    for (double i = 1.0; i < 10; i += 1) {
        B0A_values.push_back(i);
    }

    // Generating the parameter grid using nested loops
    std::vector<std::tuple<double, double, double, double, double, double, double, double>> param_grid;

    double gamma_A =  0.65;
    double gamma_B =  0.65;
    double g_A =  12;
    double g_B =  12;

    for (const double& nAtoB : nAtoB_values) {
        for (const double& nBtoA : nBtoA_values) {
            for (const double& A0B : A0B_values) {
                for (const double& B0A : B0A_values) {
                    for(int i = 0; i < 10; ++i) {
                      gamma_A=dis(gen),
                      gamma_B=dis(gen),
                      g_A=dis_g(gen),
                      g_B=dis_g(gen),
                      param_grid.push_back(std::make_tuple(nAtoB, nBtoA, A0B, B0A, gamma_A, gamma_B, g_A, g_B));
                    }
                }
            }
        }
    }

    // After defining and populating the param_grid
    std::string param_filename = "C:/UCL Research/c++/Param_ToggleSwitchBasic/ToggleSwitch_UnTuned5/parameters.csv";
    std::ofstream paramFile(param_filename);

    for (const auto& params : param_grid) {
        paramFile << std::get<0>(params) << ","
                  << std::get<1>(params) << ","
                  << std::get<2>(params) << ","
                  << std::get<3>(params) << ","
                  << std::get<4>(params) << ","
                  << std::get<5>(params) << ","
                  << std::get<6>(params) << ","
                  << std::get<7>(params) << std::endl;
    }

    paramFile.close();

    std::vector<std::vector<double>> u0(nx, std::vector<double>(ny, u_initial));
    std::vector<std::vector<double>> v0(nx, std::vector<double>(ny, v_initial));

    std::vector<std::vector<std::vector<double>>> u0_group;  // This will temporarily store groups of u0 arrays.
    std::vector<std::vector<std::vector<double>>> v0_group;  // This will temporarily store groups of u0 arrays.
    int counter = 0;
    int file_counter = 1;

    for (const auto& params : param_grid) {
        // Initialization of u0 and v0 with base values
        u0 = std::vector<std::vector<double>>(nx, std::vector<double>(ny, u_initial));
        v0 = std::vector<std::vector<double>>(nx, std::vector<double>(ny, v_initial));
        std::vector<std::vector<double>> u = u0;
        std::vector<std::vector<double>> v = v0;

        // Randomization of u0 and v0
        for (int i = 0; i < nx; ++i) {
            for (int j = 0; j < ny; ++j) {
                u0[i][j] += dis(gen);
                v0[i][j] += dis(gen);
            }
        }

        for (int m = 0; m < nsteps; ++m) {
            do_timestep(u0, u, v0, v,
                        std::get<0>(params),
                        std::get<1>(params),
                        std::get<2>(params),
                        std::get<3>(params),
                        std::get<4>(params),
                        std::get<5>(params),
                        std::get<6>(params),
                        std::get<7>(params),
                        lambda_AtoB, lambda_BtoA,
                        D, dt, dx2, dy2);
            // Check the condition after 100 steps
            if (m == 40 && getDistinctCount(u) == 1) {
                // std::cout << getUniqueCount(u) << std::endl;
                break;
            }
        }

        u0_group.push_back(u0);
        v0_group.push_back(v0);
        counter++;

        if (counter == 1000) {
            // Save the current group of u0 arrays into a file
            std::string filename = "group_u0_" + std::to_string(file_counter) + ".csv";
            std::string filename2 = "group_v0_" + std::to_string(file_counter) + ".csv";
            std::ofstream outFile("C:/UCL Research/c++/Param_ToggleSwitchBasic/ToggleSwitch_UnTuned5/states/" + filename);
            std::ofstream outFile2("C:/UCL Research/c++/Param_ToggleSwitchBasic/ToggleSwitch_UnTuned5/states/" + filename2);

            for (const auto& u0_array : u0_group) {
                for (const auto& row : u0_array) {
                    for (size_t j = 0; j < row.size(); ++j) {
                        outFile << row[j];
                        if (j < row.size() - 1)  // If it's not the last element in the row, add a tab
                            outFile << "\t";
                    }
                    outFile << std::endl;  // New line after each row
                }
                outFile << std::endl;  // Separate each 2D array (u0_array) with an extra newline
            }
            for (const auto& v0_array : v0_group) {
                for (const auto& row : v0_array) {
                    for (size_t j = 0; j < row.size(); ++j) {
                        outFile2 << row[j];
                        if (j < row.size() - 1)  // If it's not the last element in the row, add a tab
                            outFile2 << "\t";
                    }
                    outFile2 << std::endl;  // New line after each row
                }
                outFile2 << std::endl;  // Separate each 2D array (u0_array) with an extra newline
            }

            outFile.close();
            outFile2.close();
            file_counter++;
            counter = 0;
            u0_group.clear();
            v0_group.clear();
        }
    }

    // Save any remaining u0 arrays that didn't reach a full group of 100
    if (!u0_group.empty()) {
        std::string filename = "group_u0_" + std::to_string(file_counter) + ".csv";
        std::string filename2 = "group_v0_" + std::to_string(file_counter) + ".csv";
        std::ofstream outFile("C:/UCL Research/c++/Param_ToggleSwitchBasic/ToggleSwitch_UnTuned5/states/" + filename);
        std::ofstream outFile2("C:/UCL Research/c++/Param_ToggleSwitchBasic/ToggleSwitch_UnTuned5/states/" + filename2);

        for (const auto& u0_array : u0_group) {
            for (const auto& row : u0_array) {
                for (size_t j = 0; j < row.size(); ++j) {
                    outFile << row[j];
                    if (j < row.size() - 1)
                        outFile << ",";
                }
                outFile << std::endl;
            }
            outFile << std::endl;
        }
        for (const auto& v0_array : v0_group) {
            for (const auto& row : v0_array) {
                for (size_t j = 0; j < row.size(); ++j) {
                    outFile2 << row[j];
                    if (j < row.size() - 1)
                        outFile2 << "\t";
                }
                outFile2 << std::endl;
            }
            outFile2 << std::endl;
        }

        outFile.close();
        outFile2.close();
    }

    return 0;
}
