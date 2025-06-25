#ifndef GENFITFIELD_H
#define GENFITFIELD_H
//-------------------------------------------------------
//   An implementation of genfit AbsBField - BESIIIField
// Authors:
//   Zhang Yao (zhangyao@ihep.ac.cn)
//-------------------------------------------------------
//
#include "AbsBField.h"

/// Calss for translating Field into genfit::AbsBField
class BESIIIField : public genfit::AbsBField{
  public:
    BESIIIField(const char* fieldFileName, bool debug=false);
    virtual ~BESIIIField(){;}


    virtual TVector3 get(const TVector3& pos) const;
    void get(double posX, double posY, double posZ, double& Bx, double& By, double& Bz) const;
    void fieldVector(const TVector3 &pos, TVector3 &b) const;

    void setDebug(bool debug) { m_debug = debug; }

    void fieldGrid( const TVector3& r, TVector3& bf ) const;
private:
    void parseFile(const char* fieldFileName);

    std::vector<double> m_Q;
    std::vector<double> m_P;
    double m_Dxyz[3]={0,0,0};
    int m_Nxyz[3]={0,0,0};
    double m_max_FL[3]={0,0,0};
    double m_min_FL[3]={0,0,0};
    double m_zOffSet;
    bool m_debug=false;
};
#endif
