#include "TCut.h"
#include <iomanip>

// eveflag :
// 4=> 4 tracks,
// 0=> miss pi+, 1=> miss pi-, 2=> miss lepton+, 3=> miss lepton-
// 5=> more pi+, 6=> more pi-, 7=> more lepton+, 8=> more lepton-
//TCut c_bin300 = "(tppionratiom*mompionm)>0.3&&(tppionratiom*mompionm)<0.35";
//TCut c_bin350 = "(tppionratiom*mompionm)>0.35";
TCut c_bin300 = "trueptpm>0.3&&(trueptpm)<0.35";
TCut c_bin350 = "trueptpm>0.35";
TCut c_nCharge_three    = "ntrkflag==3";
TCut c_nCharge_eg_four  = "ntrkflag>=4";
TCut c_nCharge_el_two   = "ntrkflag<=2";
TCut c_three = "eveflag==1";
TCut c_four  = "eveflag==4";
TCut c_five  = "eveflag==6";
TCut c_pionm = "eveflag==1 || eveflag==4 || eveflag==6";
TCut c_pionm_noFake = "eveflag==1 || eveflag==4 ";
TCut c_rec = "recoil>3.05 && recoil<3.15 && invjpsi>3.05 && invjpsi<3.15 && pipidang<0.98 && cmslepm<1.7 && cmslepp<1.7 && cmslepm>1.4 && cmslepp>1.4 && mompionm<0.5 && mompionp<0.5";
TCut c_truth =  "recoil>3.05 && recoil<3.15 && invjpsi>3.05 && invjpsi<3.15 && pipidang<0.98 && cmslepm<1.7 && cmslepp<1.7 && cmslepm>1.4 && cmslepp>1.4 && truepm<0.5 && truepp<0.5";
TCut c_pre = c_truth;

void nTkEff(){
  TChain* m_tree1 = new TChain("infmom");
  m_tree1->Add("ana.root");

  //Ntotal
  TCut c_nTot_bin300 = c_pionm + c_bin300 + c_pre;
  TCut c_nTot_bin350 = c_pionm + c_bin350 + c_pre;
  int nTot_bin300 = m_tree1->GetEntries(c_nTot_bin300);
  int nTot_bin350 = m_tree1->GetEntries(c_nTot_bin350);

  //Ngood = 3
  TCut c_nGood3_bin300 = c_three + c_bin300 + c_pre;
  TCut c_nGood3_bin350 = c_three + c_bin350 + c_pre;
  int nGood3_bin300 = m_tree1->GetEntries(c_nGood3_bin300);
  int nGood3_bin350 = m_tree1->GetEntries(c_nGood3_bin350);

  //Ngood = 4
  TCut c_nGood4_bin300 = c_four + c_bin300 + c_pre;
  TCut c_nGood4_bin350 = c_four + c_bin350 + c_pre;
  int nGood4_bin300 = m_tree1->GetEntries(c_nGood4_bin300);
  int nGood4_bin350 = m_tree1->GetEntries(c_nGood4_bin350);

  //Ngood = 5
  TCut c_nGood5_bin300 = c_five + c_bin300 + c_pre;
  TCut c_nGood5_bin350 = c_five + c_bin350 + c_pre;
  int nGood5_bin300 = m_tree1->GetEntries(c_nGood5_bin300);
  int nGood5_bin350 = m_tree1->GetEntries(c_nGood5_bin350);

  //Ngood = 3 and Ncharge = 3
  TCut c_nCharge3_nGood3_bin300 = c_nCharge_three + c_nGood3_bin300;
  TCut c_nCharge3_nGood3_bin350 = c_nCharge_three + c_nGood3_bin350;
  int nCharge3_nGood3_bin300 = m_tree1->GetEntries(c_nCharge3_nGood3_bin300);
  int nCharge3_nGood3_bin350 = m_tree1->GetEntries(c_nCharge3_nGood3_bin350);

  //Ngood = 3 and Ncharge >= 4
  TCut c_nCharge4_nGood3_bin300 = c_nCharge_eg_four + c_nGood3_bin300;
  TCut c_nCharge4_nGood3_bin350 = c_nCharge_eg_four + c_nGood3_bin350;
  int nCharge4_nGood3_bin300 = m_tree1->GetEntries(c_nCharge4_nGood3_bin300);
  int nCharge4_nGood3_bin350 = m_tree1->GetEntries(c_nCharge4_nGood3_bin350);


  //pt>300 && pt<350
  std::cout<<"//-----------------------------"<<std::endl;
  std::cout<<"//pion_minus pt>0.3 && pt<0.35 "<<  std::endl;
  std::cout<<"//-----------------------------"<<std::endl;
  std::cout<<setprecision(2);
  std::cout<<"nTotal = "<<setw(6)<<nTot_bin300<<  std::endl;
  if (nTot_bin300 <=0) return;
  std::cout<<"nGood3 = "<<setw(6)<<nGood3_bin300<<" "<<nGood3_bin300/(double)nTot_bin300*100.<<"%"<<  std::endl;

  std::cout<<"nGood4 = "<<setw(6)<<nGood4_bin300<<" "<<nGood4_bin300/(double)nTot_bin300*100.<<"%"<<  std::endl;
  std::cout<<"nGood5 = "<<setw(6)<<nGood5_bin300<<" "<<nGood5_bin300/(double)nTot_bin300*100.<<"%"<<  std::endl;
  std::cout<<"nGood3,nCharge3 = "<<setw(6)<<nCharge3_nGood3_bin300<<" "<<nCharge3_nGood3_bin300/(double)nTot_bin300*100.<<"%"<<  std::endl;
  std::cout<<"nGood3,nCharge4 = "<<setw(6)<<nCharge4_nGood3_bin300<<" "<<nCharge4_nGood3_bin300/(double)nTot_bin300*100.<<"%"<<  std::endl;

  //pt>350 && pt<350
  std::cout<<"//-----------------------------"<<std::endl;
  std::cout<<"//pion_minus pt>0.35 "<<  std::endl;
  std::cout<<"//-----------------------------"<<std::endl;
  std::cout<<"nTotal = "<<setw(6)<<nTot_bin350<<  std::endl;
  if (nTot_bin350 <=0) return;
  std::cout<<"nGood3 = "<<setw(6)<<nGood3_bin350<<" "<<nGood3_bin350/(double)nTot_bin350*100.<<"%"<<  std::endl;
  std::cout<<"nGood4 = "<<setw(6)<<nGood4_bin350<<" "<<nGood4_bin350/(double)nTot_bin350*100.<<"%"<<  std::endl;
  std::cout<<"nGood5 = "<<setw(6)<<nGood5_bin350<<" "<<nGood5_bin350/(double)nTot_bin350*100.<<"%"<<  std::endl;
  std::cout<<"nGood3,nCharge3 = "<<setw(6)<<nCharge3_nGood3_bin350<<" "<<nCharge3_nGood3_bin350/(double)nTot_bin350*100.<<"%"<<  std::endl;
  std::cout<<"nGood3,nCharge4 = "<<setw(6)<<nCharge4_nGood3_bin350<<" "<<nCharge4_nGood3_bin350/(double)nTot_bin350*100.<<"%"<<  std::endl;

}
