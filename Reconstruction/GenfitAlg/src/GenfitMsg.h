#ifndef GENFITMSG_H
#define GENFITMSG_H


#include "GaudiKernel/ServiceHandle.h"
#include "GaudiKernel/IMessageSvc.h"
#include "GaudiKernel/MsgStream.h"
#include "TVector3.h"

class GenfitMsg {
  public:
    static MsgStream Get();
  private:
    GenfitMsg(){};
    ~GenfitMsg();
    static MsgStream* log;

};

#endif

