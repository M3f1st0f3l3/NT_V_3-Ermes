#include <iostream>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include "constants.h"
#include "NT_functions.h"

// This script has the scope of storing the various function that I'm writing in order to make my core function more clear

// #define Avogadro_Number 6.02214076e23
// #define Boltzmann_const 8.6173332621e-5
// #define PI acos(-1)

// Function that evaluates the number of nuclei in the target
double Number_of_targets(double target_mass, double massnumber, double abundance)
{
  return (abundance * target_mass * Avogadro_Number) / massnumber; //This equation has to be corrected if we treat more species initially
}

// This function evaluates the microscopic cross section for a certain nuclei with it's density and crosssection Known

double MacroxSect(double density_cm3, double crossection)
{

  return density_cm3 * crossection;
  
};

// I will define a function that will help me to count the number of rows and ones that will help me counts the columns

int Number_of_rows(const std::string &Filename)
{

  std::fstream inputFile(Filename);
  if (!inputFile.is_open())
  {
    std::cerr << "Error: Unable to open the file!\n";

    return -1; // Return error code
  }

  // Ignore the first row
  std::string header;
  getline(inputFile, header);

  std::string line;
  int rows_counter = 0;
  while (getline(inputFile, line))
  {
    rows_counter++;
  }

  inputFile.close();
  return rows_counter;
};

// This second function acts like above but it's for files which doesn't contains headers
int raw_Number_of_rows(const std::string &Filename)
{

  std::fstream inputFile(Filename);
  // inputFile.open();

  if (!inputFile.is_open())
  {
    std::cerr << "Error: Unable to open the file!\n";

    return -1; // Return error code
  }

  std::string line;
  int rows_counter = 0;
  while (getline(inputFile, line))
  {

    rows_counter++;
  }

  inputFile.close();
  return rows_counter;
};

int Number_of_Columns( const std::string &Filename)
{

  std::fstream inputFile(Filename);
  // inputFile.open();

  if (!inputFile.is_open())
  {
    std::cout << "Error: Unable to open the file!\n";
    return 1; // Return error code
  }

  // Ignore the first row
  std::string header;
  getline(inputFile, header);

  int Columns_counter = 0;
  std::string line;

  if (getline(inputFile, line))
  {

    std::istringstream iss(line);
    std::string column;

    while (iss >> column)
    {

      Columns_counter++;
    }
  }

  inputFile.close();
  return Columns_counter;
}

double NT_modulus_2D(double x, double y)
{

  return sqrt(x * x + y * y);
}

double random_cosinetheta()
{
  return 2 * drand48() - 1;
}

//To reduce symmetry outputs i will define a random sign function
double random_sign(double eta) {
  return cos(2 * PI * eta) / abs(cos(2 * PI * eta)) ;
}
// This functions will give the value of the other two director cosines


//double coin_1 = drand48(); // This parameter will help me to evaluate the functions

double random_costheta_y(double costheta, double coin)
{

  if (costheta > 1)
  {

    std::cerr << "Invalid argument" << std::endl;
    return -1;
  }

  if (costheta < -1)
  {

    std::cerr << "Invalid argument" << std::endl;
    return -1;
  }
  return (2*coin - 1)*sqrt(1-costheta*costheta) ;
}

double random_costheta_z(double costheta_x, double coin)
{
  double coin_0 = drand48();
  return 2*random_sign(coin_0)*sqrt(coin*(1-coin)*(1-costheta_x*costheta_x)) ;
}
//The written above director cosines are old and obsolete. They are still there to take a trace of an old attempt
double ac_volume(int i, double A, double B, double C)
{
  // if we want to evaluate the volume of a sphere we only need the parameters shape and A, which in this case heve to be the radius of the sphere, so the other two parameters have to be 0
  int spherical_shape = 0;
  int Full_cylindrical_shape = 1;
  int cave_cylindrical_shape = 2;
  int box_shape = 3;
  double Volume = 0 ;
  if (i == spherical_shape)
  {
    Volume = (4.0 / 3.0) * 3.14 * pow(A, 3);
    return Volume ; 
  }

  // If we got a  full Cylindrical shape
  // A = radius
  // B = height
  if (i == Full_cylindrical_shape)
  {
    double basesurface = 3.14 * pow(A, 2);
    Volume = basesurface * B;
    return Volume ;
  }

  // If we got a cave Cylindrical shape
  // A=radius_1
  // B=radius_2
  // C=height
  if (i == cave_cylindrical_shape)
  {
    double volume_1 = 3.14 * pow(A, 2) * C;
    double volume_2 = 3.14 * pow(B, 2) * C;
    if (A > B)
    {
      Volume = volume_1 - volume_2;
      return Volume ;
    }
    else
    {
      Volume = volume_2 - volume_1;
      return Volume ;
    }
  }

  // If we got a box shape
  // A,B and C will be the sides
  if (i == box_shape)
  {
    Volume = A * B * C;
    return Volume ;
  }
  return 0;
}

double E_from_Max_Boltz(double T, double eta)
{

  double En = 0; // eV
  double N = 0;
  double Integral = 0.0;
  double boltzmann = 8.6173332621e-5;
  double beta = 1 / (boltzmann * T);
  double dE = pow(beta, -1) * 0.0001;
  double confront = eta / 10;
  while (Integral <= 1)
  {
    En = dE * N;
    double argument = -beta * En;
    double distribution = 2 * sqrt((pow(beta, 3) * En) / 3.14) * exp(argument);
    Integral = Integral + distribution * dE;
    // std::cout << En << " " << distribution << " " << Integral << "\n";
    N++;
    if ( abs(Integral - eta) < confront )
      break;
  }

  return En;
}

void fill_matrix(std::string &filename, double **a, int rows, int columns)
{

  // Remove the first line  of the file, if it has an header -> can be updated for letting me choose
  std::string header;
  std::ifstream inputFile(filename);
  getline(inputFile, header);

  // counts the number of rows and columns in the file
  //rows = Number_of_rows(filename); //never used but i take it here for now
  columns = Number_of_Columns(filename);

  // Read the file and fill the matrix
  std::string line;
  int i = 0;
  while (getline(inputFile, line))
  {
    std::stringstream ss(line);
    for (int j = 0; j < columns; j++)
    {
      ss >> a[i][j];
    }
    i++;

    if(i>rows) break;
    
  }
  inputFile.close();
}

void fill_matrix(std::string &filename, double **a, int rows)
{

  std::ifstream inputFile(filename);

  // counts the number of rows and columns in the file
  //rows = Number_of_rows(filename); //never used but i take it here for now
  int columns = Number_of_Columns(filename);

  // Read the file and fill the matrix
  std::string line;
  int i = 0;
  while (getline(inputFile, line))
  {
    std::stringstream ss(line);
    for (int j = 0; j < columns; j++)
    {
      ss >> a[i][j];
    }
    i++;
  }
  inputFile.close();
}


//A is the atomic number 
//This describes the fraction of energy loss by a neutron during an impact
double fraction(double A)
{
  return 2 * A / pow(1 + A, 2);
}

double ac_Temperature(double mean_neutrons)
{

  double a = 0.997;
  double b = 0.125;

  double temperature_eV = (a + b * mean_neutrons) * pow(10, 6);
  double temperature_K = temperature_eV / Boltzmann_const;

  return temperature_K;
}
