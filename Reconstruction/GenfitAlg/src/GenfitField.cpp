#include "GenfitField.h"
#include "CLHEP/Matrix/Vector.h"
//#include "GaudiKernel/SmartDataPtr.h"
#include "GaudiKernel/ISvcLocator.h"
#include "GaudiKernel/Bootstrap.h"
#include "GenfitUnit.h"
#include "HEPUnits.h"
#include "MagneticFieldSvc/IBesMagFieldSvc.h"


#ifndef ENABLE_BACKWARDS_COMPATIBILITY
//  backwards compatibility will be enabled ONLY in CLHEP 1.9
typedef HepGeom::Point3D<double> HepPoint3D;
typedef HepGeom::Vector3D<double> HepVector3D;
#endif


///-------------------------------------------------------------
/// GenfitField constructor
///-------------------------------------------------------------
GenfitField::GenfitField()
{
    StatusCode sc = Gaudi::svcLocator()->service("MagneticFieldSvc", m_besMagFieldSvc);
    if (!m_besMagFieldSvc)
    {
        std::cout << "FATAL! GenfitField could not load MagneticFieldSvc!" << std::endl;
    }
}

///-------------------------------------------------------------
/// GenfitField get field value by TVector3
///-------------------------------------------------------------
/// unit in genfit is cm and kGauss
TVector3 GenfitField::get(const TVector3 &pos) const
{
    double B[3];
    get(pos.X(), pos.Y(), pos.Z(), B[0], B[1], B[2]);
    return TVector3(B[0], B[1], B[2]);
}

///-------------------------------------------------------------
/// GenfitField get field value by double
///-------------------------------------------------------------
/// unit in genfit for position is cm and Bxyz is kGauss
/// unit in IMagneticFieldSvc is HEPUnit Tesla(1 in BESII) and cm
void GenfitField::get(const double &posX, const double &posY, const double &posZ,
                      double &Bx, double &By, double &Bz) const
{
    HepPoint3D R(posX / unit::mm, posY / unit::mm, posZ / unit::mm);
    HepVector3D B;
    StatusCode sc = m_besMagFieldSvc->fieldVector(R, B);
    Bx = B.x() * 10000; /// unit::gauss;
    By = B.y() * 10000; /// unit::gauss;
    Bz = B.z() * 10000; /// unit::gauss;

    // std::cout<<"GenfitField "<<Form("xyz(%f,%f,%f)cm B(%f,%f,%f)kilogauss",posX,posY,posZ,Bx,By,Bz)<<std::endl;
}
