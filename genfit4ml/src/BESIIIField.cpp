#include "BESIIIField.h"
#include "Genfit4MLUtil.h"
#include <fstream>
#include <iostream>
using namespace std;

///-------------------------------------------------------------
/// BESIIIField constructor
///-------------------------------------------------------------
BESIIIField::BESIIIField(const char *fieldFileName, int debug)
{
    m_debug = debug;
    parseFile(fieldFileName);
}

///-------------------------------------------------------------
/// BESIIIField get field value by double
///-------------------------------------------------------------
/// unit in genfit for position is cm and Bxyz is kGauss
/// unit in IMagneticFieldSvc is HEPUnit Tesla(1 in BESIII) and cm
TVector3 BESIIIField::get(const TVector3 &pos) const
{
    double Bx, By, Bz;
    get(pos.X(), pos.Y(), pos.Z(), Bx, By, Bz);
    return TVector3(Bx, By, Bz);
}

void BESIIIField::get(double posX, double posY, double posZ, double &Bx, double &By, double &Bz) const
{
    /// get field from the IMagneticFieldSvc
    TVector3 pos(posX * GenfitUnit::cm, posY * GenfitUnit::cm, posZ * GenfitUnit::cm);
    TVector3 B;
    this->fieldVector(pos, B);
    Bx = B.X() *10000;
    By = B.Y() *10000;
    Bz = B.Z() *10000;

    if (m_debug>0)
    {
        std::cout << "BESIIIField " << pos.X() << " " << pos.Y() << " " << pos.Z() << " " << Bx << " " << By << " " << Bz << std::endl;
    }
}

// ---------------------------------------------------------------------------
// Routine: parseFile
// Purpose: Parses the file and fill a magnetic field vector
// ---------------------------------------------------------------------------
void BESIIIField::parseFile(const char *fieldFileName)
{

    char line[255];
    std::ifstream infile(fieldFileName);
    if (m_debug>0)
    {
        std::cout << "Reading field map from file: " << fieldFileName << std::endl;
    }

    if (infile)
    {
        // Skip the header till PARAMETER
        do
        {
            infile.getline(line, 255);
        } while (line[0] != 'P');

        // Get the PARAMETER
        std::string sPar[2];
        char *token = strtok(line, " ");
        int ip = 0;
        do
        {
            if (token)
            {
                sPar[ip] = token;
                token = strtok(NULL, " ");
            }
            else
                continue;
            ip++;
        } while (token != NULL);
        long int npar = atoi(sPar[1].c_str());

        // Skip the header till GEOMETRY
        do
        {
            infile.getline(line, 255);
        } while (line[0] != 'G');

        // Skip any comment before GEOMETRY
        do
        {
            infile.getline(line, 255);
        } while (line[0] != '#');

        // Get the GEOMETRY
        infile.getline(line, 255);
        if (m_debug>0)
        {
            std::cout << line << std::endl;
        }
        std::string sGeom[7];
        token = strtok(line, " ");
        int ig = 0;
        do
        {
            if (token)
            {
                sGeom[ig] = token;
                token = strtok(NULL, " ");
            }
            else
                continue;
            ig++;
        } while (token != NULL);
        if (m_debug>0)
        {
            std::cout << "sGeom " << sGeom[0] << " " << sGeom[1] << " " << sGeom[2] << " " << sGeom[3] << " " << sGeom[4] << " " << sGeom[5] << " " << sGeom[6] << std::endl;
        }

        // Grid dimensions are given in cm in CDF file. Convert to CLHEP units
        m_Dxyz[0] = atof(sGeom[0].c_str()) * CLHEPUnit::cm;
        m_Dxyz[1] = atof(sGeom[1].c_str()) * CLHEPUnit::cm;
        m_Dxyz[2] = atof(sGeom[2].c_str()) * CLHEPUnit::cm;
        m_Nxyz[0] = atoi(sGeom[3].c_str());
        m_Nxyz[1] = atoi(sGeom[4].c_str());
        m_Nxyz[2] = atoi(sGeom[5].c_str());
        m_zOffSet = atof(sGeom[6].c_str()) * CLHEPUnit::cm;

        if (m_debug>0)
        {
            std::cout << "m_Dxyz[0] " << m_Dxyz[0] << " m_Dxyz[1] " << m_Dxyz[1] << " m_Dxyz[2] " << m_Dxyz[2] << std::endl;
            std::cout << "m_Nxyz[0] " << m_Nxyz[0] << " m_Nxyz[1] " << m_Nxyz[1] << " m_Nxyz[2] " << m_Nxyz[2] << std::endl;
        }
        // Number of lines with data to be read
        long int nlines = (npar - 7) / 3;

        // Check number of lines with data read in the loop
        long int ncheck = 0;

        // Skip comments and fill a vector of magnetic components for the
        // x, y and z positions given in GEOMETRY

        while (infile)
        {
            // parse each line of the file,
            // comment lines begin with '#' in the cdf file
            infile.getline(line, 255);
            if (line[0] == '#')
                continue;
            std::string gridx, gridy, gridz, sFx, sFy, sFz;
            char *tokenData = strtok(line, " ");
            if (tokenData)
            {
                gridx = tokenData;
                tokenData = strtok(NULL, " ");
            }
            else
                continue;
            if (tokenData)
            {
                gridy = tokenData;
                tokenData = strtok(NULL, " ");
            }
            else
                continue;
            if (tokenData)
            {
                gridz = tokenData;
                tokenData = strtok(NULL, " ");
            }
            else
                continue;
            if (tokenData)
            {
                sFx = tokenData;
                tokenData = strtok(NULL, " ");
            }
            else
                continue;
            if (tokenData)
            {
                sFy = tokenData;
                tokenData = strtok(NULL, " ");
            }
            else
                continue;
            if (tokenData)
            {
                sFz = tokenData;
                tokenData = strtok(NULL, " ");
            }
            else
                continue;
            if (tokenData != NULL)
                continue;
            // Grid position
            double gx = atof(gridx.c_str()) * CLHEPUnit::m;
            double gy = atof(gridy.c_str()) * CLHEPUnit::m;
            double gz = atof(gridz.c_str()) * CLHEPUnit::m;
            // Field values are given in tesla in CDF file. Convert to CLHEP units
            double fx = atof(sFx.c_str()) * CLHEPUnit::tesla;
            double fy = atof(sFy.c_str()) * CLHEPUnit::tesla;
            double fz = atof(sFz.c_str()) * CLHEPUnit::tesla;
            // for debug
            if (m_debug>0)
            {
                cout << "gxyz, fxyz is " << gx << ", " << gy << ", " << gz << "," << fx << ", " << fy << ", " << fz << endl;
            }

            // Fill the postion to the vector
            m_P.push_back(gx);
            m_P.push_back(gy);
            m_P.push_back(gz);
            // Add the magnetic field components of each point to
            // sequentialy in a vector
            m_Q.push_back(fx);
            m_Q.push_back(fy);
            m_Q.push_back(fz);
            // counts after reading and filling to match the number of lines
            ncheck++;
        }
        infile.close();
        if (nlines != ncheck)
        {
            cout << "nline is " << nlines << "; ncheck is " << ncheck
                 << " Number of points in field map does not match!" << endl;
            exit(1);
        }
    }
    else
    {
        std::cout << "Error opening file: " << fieldFileName << std::endl;
        exit(1);
    }

    for (int iC = 0; iC < 2; ++iC)
    {
        m_min_FL[iC] = -90.0 * CLHEPUnit::cm;
        m_max_FL[iC] = m_min_FL[iC] + (m_Nxyz[iC] - 1) * m_Dxyz[iC];
    }
    m_min_FL[2] = -120.0 * CLHEPUnit::cm;
    m_max_FL[2] = m_min_FL[2] + (m_Nxyz[2] - 1) * m_Dxyz[2];

    if(m_debug>0){
        std::cout << " finish reading file " << std::endl;
    }
    return;
}

void BESIIIField::fieldVector(const TVector3 &newr, TVector3 &newb) const
{
    // reference frames defined by simulation and SCM are different. In simulation: x--south to north, y--down to up, but in SCM: x--north to south, y--down to up
    TVector3 r(-newr.X(), newr.Y(), -newr.Z());
    if (-1.2 * CLHEPUnit::m < r.Z() && r.Z() < 1.2 * CLHEPUnit::m && 0 * CLHEPUnit::m <= std::sqrt(r.X() * r.X() + r.Y() * r.Y()) && std::sqrt(r.X() * r.X() + r.Y() * r.Y()) < 0.9 * CLHEPUnit::m)
    {
        this->fieldGrid(r, newb);
    }
    else
    {
        if (m_debug>0)
        {
            std::cout << "BESIIIField::fieldVector: out of range. Use (0,0,1) tesla" << std::endl;
        }
        newb.SetXYZ(0, 0, 1 * CLHEPUnit::tesla); // m tesla
    }
}

//=============================================================================
// routine to fill the field vector
//=============================================================================
void BESIIIField::fieldGrid(const TVector3 &r, TVector3 &bf) const
{

    bf[0] = 0.0;
    bf[1] = 0.0;
    bf[2] = 0.0;

    ///  Linear interpolated field
    double z = r.Z() - m_zOffSet;
    if (z < m_min_FL[2] || z > m_max_FL[2])
        return;
    double x = r.X();
    if (x < m_min_FL[0] || x > m_max_FL[0])
        return;
    double y = r.Y();
    if (y < m_min_FL[1] || y > m_max_FL[1])
        return;
    int i = int((x - m_min_FL[0]) / m_Dxyz[0]);
    int j = int((y - m_min_FL[1]) / m_Dxyz[1]);
    int k = int((z - m_min_FL[2]) / m_Dxyz[2]);

    int ijk000 = 3 * (m_Nxyz[0] * (m_Nxyz[1] * k + j) + i);
    int ijk001 = 3 * (m_Nxyz[0] * (m_Nxyz[1] * (k + 1) + j) + i);
    int ijk010 = 3 * (m_Nxyz[0] * (m_Nxyz[1] * k + j + 1) + i);
    int ijk011 = 3 * (m_Nxyz[0] * (m_Nxyz[1] * (k + 1) + j + 1) + i);
    int ijk100 = 3 * (m_Nxyz[0] * (m_Nxyz[1] * k + j) + i + 1);
    int ijk101 = 3 * (m_Nxyz[0] * (m_Nxyz[1] * (k + 1) + j) + i + 1);
    int ijk110 = 3 * (m_Nxyz[0] * (m_Nxyz[1] * k + j + 1) + i + 1);
    int ijk111 = 3 * (m_Nxyz[0] * (m_Nxyz[1] * (k + 1) + j + 1) + i + 1);

    double cx000 = m_Q[ijk000];
    double cx001 = m_Q[ijk001];
    double cx010 = m_Q[ijk010];
    double cx011 = m_Q[ijk011];
    double cx100 = m_Q[ijk100];
    double cx101 = m_Q[ijk101];
    double cx110 = m_Q[ijk110];
    double cx111 = m_Q[ijk111];
    double cy000 = m_Q[ijk000 + 1];
    double cy001 = m_Q[ijk001 + 1];
    double cy010 = m_Q[ijk010 + 1];
    double cy011 = m_Q[ijk011 + 1];
    double cy100 = m_Q[ijk100 + 1];
    double cy101 = m_Q[ijk101 + 1];
    double cy110 = m_Q[ijk110 + 1];
    double cy111 = m_Q[ijk111 + 1];
    double cz000 = m_Q[ijk000 + 2];
    double cz001 = m_Q[ijk001 + 2];
    double cz010 = m_Q[ijk010 + 2];
    double cz011 = m_Q[ijk011 + 2];
    double cz100 = m_Q[ijk100 + 2];
    double cz101 = m_Q[ijk101 + 2];
    double cz110 = m_Q[ijk110 + 2];
    double cz111 = m_Q[ijk111 + 2];
    double hx1 = (x - m_min_FL[0] - i * m_Dxyz[0]) / m_Dxyz[0];
    double hy1 = (y - m_min_FL[1] - j * m_Dxyz[1]) / m_Dxyz[1];
    double hz1 = (z - m_min_FL[2] - k * m_Dxyz[2]) / m_Dxyz[2];
    double hx0 = 1.0 - hx1;
    double hy0 = 1.0 - hy1;
    double hz0 = 1.0 - hz1;
    double h000 = hx0 * hy0 * hz0;
    if (fabs(h000) > 0.0 && cx000 > 9.0e5 && cy000 > 9.0e5 && cz000 > 9.0e5)
        return;

    double h001 = hx0 * hy0 * hz1;
    if (fabs(h001) > 0.0 && cx001 > 9.0e5 && cy001 > 9.0e5 && cz001 > 9.0e5)
        return;

    double h010 = hx0 * hy1 * hz0;
    if (fabs(h010) > 0.0 && cx010 > 9.0e5 && cy010 > 9.0e5 && cz010 > 9.0e5)
        return;

    double h011 = hx0 * hy1 * hz1;
    if (fabs(h011) > 0.0 && cx011 > 9.0e5 && cy011 > 9.0e5 && cz011 > 9.0e5)
        return;

    double h100 = hx1 * hy0 * hz0;
    if (fabs(h100) > 0.0 && cx100 > 9.0e5 && cy100 > 9.0e5 && cz100 > 9.0e5)
        return;

    double h101 = hx1 * hy0 * hz1;
    if (fabs(h101) > 0.0 && cx101 > 9.0e5 && cy101 > 9.0e5 && cz101 > 9.0e5)
        return;

    double h110 = hx1 * hy1 * hz0;
    if (fabs(h110) > 0.0 && cx110 > 9.0e5 && cy110 > 9.0e5 && cz110 > 9.0e5)
        return;

    double h111 = hx1 * hy1 * hz1;
    if (fabs(h111) > 0.0 && cx111 > 9.0e5 && cy111 > 9.0e5 && cz111 > 9.0e5)
        return;

    bf(0) = (cx000 * h000 + cx001 * h001 + cx010 * h010 + cx011 * h011 + cx100 * h100 +
             cx101 * h101 + cx110 * h110 + cx111 * h111);
    bf(1) = (cy000 * h000 + cy001 * h001 + cy010 * h010 + cy011 * h011 + cy100 * h100 +
             cy101 * h101 + cy110 * h110 + cy111 * h111);
    bf(2) = (cz000 * h000 + cz001 * h001 + cz010 * h010 + cz011 * h011 + cz100 * h100 +
             cz101 * h101 + cz110 * h110 + cz111 * h111);
    return;
}