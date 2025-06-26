#ifndef GENFITFIELD_H
#define GENFITFIELD_H
//-------------------------------------------------------
//   An implementation of genfit AbsBField - GenfitField
//   Authors:
//   Zhang Yao (zhangyao@ihep.ac.cn)
//-------------------------------------------------------

#include "AbsBField.h"

class IBesMagFieldSvc;

class GenfitField : public genfit::AbsBField{
  public:
    GenfitField();
    virtual ~GenfitField(){;}

    IBesMagFieldSvc *m_besMagFieldSvc{nullptr};

    TVector3 get(const TVector3& pos) const;
    void get(const double& posX, const double& posY, const double& posZ,
        double& Bx, double& By, double& Bz) const;
};
#endif
