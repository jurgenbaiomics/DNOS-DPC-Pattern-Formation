#include <iostream>
#include <stdlib.h>
#include <unistd.h>
#include <time.h>
#include <fstream>
#include <cmath>
#include <string>
#include <sstream>
#include <set>
#include <tuple>
#include <ctime>
#include <algorithm>

// ************************************************************
// gcc PDE_LinOrgTuringPStatesCore.cpp -lstdc++ -o PDE_PDE_LinOrgTuringPStatesCore.exe
//
//.\PDE_LinOrgTuringPStatesCore.exe 80 500
//
// ************************************************************

#define INDEX(x,y) ((x)+(WIDTH*(y)))
using namespace std;

void randomGridUniform(double *a,long SIZE)
{
  for (int i = 0; i < SIZE*SIZE; i++)
  {
    if((double)rand() / RAND_MAX<=0.5)
    {
      a[i] = 1 + 0.03;
    }
    else {
      a[i] = 1 - 0.03;
    }
  }
}

// Defining function to simulate cellular automata
void cellular_automata(double *a,double *b,double *c,double *d,int du, int dv, float pa,float pb,float pc,float pd,long SIZE)
{
  int mx, my, mxm, mym, i, j;
  float Dh, Dt, uC, uR, uL, uU, uD, Du, Dv, vC, vR, vL, vU, vD, uLap, vLap, Ru, Rv;

  Dh = 1./SIZE;
  Dt = 0.02;

  Du = pow(10.0, -du);
  Dv = pow(10.0, -dv);

  // evaluating a cell
  for (long x = 0; x < SIZE; x++)
  {
    for (long y = 0; y < SIZE; y++)
    {
      mx = (((x+1) % SIZE) + SIZE) % SIZE;
      my = (((y+1) % SIZE) + SIZE) % SIZE;
      mxm = (((x-1) % SIZE) + SIZE) % SIZE;
      mym = (((y-1) % SIZE) + SIZE) % SIZE;

      uC = a[y*SIZE+x];
      uR = a[y*SIZE+mx];
      uL = a[y*SIZE+mxm];
      uU = a[my*SIZE+x];
      uD = a[mym*SIZE+x];

      vC = b[y*SIZE+x];
      vR = b[y*SIZE+mx];
      vL = b[y*SIZE+mxm];
      vU = b[my*SIZE+x];
      vD = b[mym*SIZE+x];

      uLap = (uR + uL + uU + uD - 4 * uC) / pow(Dh,2.0);
      vLap = (vR + vL + vU + vD - 4 * vC) / pow(Dh,2.0);
      Ru = pa*(uC-1) + pb*(vC-1);
      Rv = pc*(uC-1) + pd*(vC-1);
      c[y*SIZE+x] = uC + (Ru + Du * uLap) * Dt;
      d[y*SIZE+x] = vC + (Rv + Dv * vLap) * Dt;
    }
  }
  // Copy buffer to array
  for (int i = 0; i < SIZE*SIZE; i++) {
    a[i] = c[i];
  }
  for (int i = 0; i < SIZE*SIZE; i++) {
    b[i] = d[i];
  }
}

// main function
int main(int argc, char** argv)
{
    long SIZE=atof(argv[1]);

    double *a, *b, *c, *d;
    int iter, loop;

    //srand(time(0));

    // allocating space for grid
    a=(double*)malloc(SIZE*SIZE*sizeof(double));
    b=(double*)malloc(SIZE*SIZE*sizeof(double));
    c=(double*)malloc(SIZE*SIZE*sizeof(double));
    d=(double*)malloc(SIZE*SIZE*sizeof(double));

    ofstream outputfile;
    outputfile.open("C:/UCL Research/c++/Param_PDE_LinOrigTuringP/LinOrigTuringP_params.txt");

//    for (float du = 3.2; du < 3.3;du+=0.1)
    for (float du = 3; du < 5;du+=0.2)
    {
//      for (float dv = 4.7; dv < 4.8;dv+=0.1)
      for (float dv = 3; dv < 5;dv+=0.2)
      {
        for (float pa = -2; pa < 2.2;pa+=0.2)
        {
          for (float pb = -2; pb < 2.2;pb+=0.2)
          {
                for (float pc = -2; pc < 2.2;pc+=0.2)
                {
                  for (float pd = -2; pd < 2.2;pd+=0.2)
                  {
                      string sdu(std::to_string(ceil(du * 100.0) / 100.0).substr(0,3));
                      string sdv(std::to_string(ceil(dv * 100.0) / 100.0).substr(0,3));
                      string spa(std::to_string(pa).substr(0,5));
                      string spb(std::to_string(pb).substr(0,5));
                      string spc(std::to_string(pc).substr(0,5));
                      string spd(std::to_string(pd).substr(0,5));

                      cout << "C:/UCL Research/c++/Param_PDE_LinOrigTuringP/LinOrigTuringP_"+sdu+"_"+sdv+"/states/output_"+spa+"_"+spb+"_"+spc+"_"+spd+".txt" << endl;

                      outputfile.open("C:/UCL Research/c++/Param_PDE_LinOrigTuringP/LinOrigTuringP_"+sdu+"_"+sdv+"/states/output_"+spa+"_"+spb+"_"+spc+"_"+spd+".txt");

                      randomGridUniform(a,SIZE);
                      randomGridUniform(b,SIZE);

                      loop = atof(argv[2]);
                      //outputfile << lb << " "<< ra << " " << ri << " " << wa << " " << wi << " ";
                      while (loop > 0)
                      {
                        cellular_automata(a,b,c,d,du,dv,pa,pb,pc,pd,SIZE);

                        loop--;
                      }
                      for (int x = 0; x < SIZE*SIZE;x++)
                      {
                          outputfile << a[x] << " ";
                      }
                      outputfile << endl;
                      outputfile.close();

                  }
                }
          }
        }
      }
    }

	//deallocating the space
  free(a);
  free(b);
  return 0;
  // End of the Program
}
