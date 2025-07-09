#include "GenfitMsg.h"

MsgStream* GenfitMsg::log = nullptr;

MsgStream GenfitMsg::GenfitMsg::Get(){
  if(nullptr == log){
    ServiceHandle<IMessageSvc> msgh("MessageSvc","GenfitMsg");
    log = new MsgStream(&(*msgh), "GenfitMsg");
    (*log) << MSG::DEBUG << "initialize GenfitMsg" << endmsg;
  }
  return (*log);
}

GenfitMsg::~GenfitMsg(){
  delete log;
}
