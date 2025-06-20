#include "TCut.h"

const int NBIN = 7;
const int N = 0;//0 pt, 1 phi, 2 theta
TCut m_cut_four = "eveflag==4";
TCut m_cut_pionp = "eveflag==0 || eveflag==4 || eveflag==5";
TCut m_cut_pionm = "eveflag==1 || eveflag==4 || eveflag==6";
TCut m_cut_pionp_noFake = "eveflag==0 || eveflag==4 ";
TCut m_cut_pionm_noFake = "eveflag==1 || eveflag==4 ";
TCut m_cut_pre =  "recoil>3.05 && recoil<3.15 && invjpsi>3.05 && invjpsi<3.15 && pipidang<0.98 && cmslepm<1.7 && cmslepp<1.7 && cmslepm>1.4 && cmslepp>1.4 && mompionm<0.5 && mompionp<0.5";
TCut m_cut = m_cut_pre + m_cut_four;
string ptVarp("tppionratiop*mompionp>>");
string ptVarm("tppionratiom*mompionm>>");
string phiVar("phi>>");
string thetaVar("costhe>>");
string var[3][2] = {ptVarp,ptVarm,phiVar,phiVar,thetaVar,thetaVar};
Double_t ax[3][4]={
  0.05,0.66,0.4,1.,//pt
  -3.2,0.9,3.2,0.95,//phi
  -1.,0.8,1.,0.95};//theta

Double_t min[3] = {0.05, -3.2, -1.};
Double_t max[3] = {0.4,   3.2,  1.};

Double_t m_min = min[N];
Double_t m_max = max[N];

double markerSize = 1.5;

TCut m_cut_thetap_barrel = "abs(costhe[0])<0.7";
TCut m_cut_thetam_barrel = "abs(costhe[1])<0.7";
TCut m_cut_thetap = "";
//TCut m_cut_thetam = "";
TCut m_cut_thetam = m_cut_thetam_barrel;


void f_eff(TTree &*m_tree, TString &str_variable, Int_t m_bins, Double_t m_l, Double_t m_r, TCut &cut_type, TCut &cut_theta, TCut &cut_run, Double_t &*m_eff, Double_t &*m_err, Double_t &*m_xcen, Double_t &*m_xerr){

  TH1F *hthree = new TH1F("hthree","hthree", m_bins, m_l, m_r);
  TH1F *hfour = new TH1F("hfour","hfour", m_bins, m_l, m_r);
  TString str_draw_three = str_variable + "hthree" ;
  TString str_draw_four = str_variable + "hfour" ;
  m_tree->Draw(str_draw_three, m_cut_pre + cut_theta + cut_type + cut_run);
  m_tree->Draw(str_draw_four, m_cut + cut_theta + cut_run);


  for(Int_t i=1; i<(m_bins+1); i++){
    m_eff[i-1] = hthree->GetBinContent(i)>hfour->GetBinContent(i) ? hfour->GetBinContent(i)/hthree->GetBinContent(i) : 1.0;
    m_err[i-1] = hthree->GetBinContent(i)>0 ? sqrt((1-m_eff[i-1])/((hthree->GetBinContent(i)))): 0 ;
    cout << "i= " << i << "   eff: " << m_eff[i-1] << "   err: " << m_err[i-1] << "  three events: " << hthree->GetBinContent(i) << "  four events: " << hfour->GetBinContent(i) << endl;
    m_xcen[i-1] = m_min+(i-1)*(m_max-m_min)/m_bins+(m_max-m_min)/(2*m_bins);
    m_xerr[i-1] = (m_max-m_min)/(2*m_bins);
  }
  delete hthree;
  delete hfour;
  cout << "successful return here" << endl;
}

void eff(TString file_name="",  TCut m_cut_run="", TString tree_name="infmom", Int_t m_bins=NBIN){

  gROOT->SetStyle("Plain");


  //new pat
  TChain* m_tree1 = new TChain(tree_name);
  m_tree1->Add("ana.root");

  Double_t m_pip_eff1[NBIN], m_pip_err1[NBIN], m_pim_eff1[NBIN], m_pim_err1[NBIN];
  Double_t m_xcen[NBIN], m_xerr[NBIN];
  //f_eff(m_tree1, var[N][0].c_str() , m_bins, m_min, m_max, m_cut_pionp, m_cut_thetap,m_cut_run, m_pip_eff1, m_pip_err1, m_xcen, m_xerr);

  f_eff(m_tree1, var[N][1].c_str() , m_bins, m_min, m_max, m_cut_pionm, m_cut_thetam,m_cut_run, m_pim_eff1, m_pim_err1, m_xcen, m_xerr);


  // create the TGraphErrors and draw it
  TCanvas *c1 = new TCanvas("c1","c1",0,0,800,600);

  c1->cd(1);
  TH1F* h_frame = (TH1F*) c1->DrawFrame(ax[N][0],ax[N][1],ax[N][2],ax[N][3]);
  c1->SetGridx();
  c1->SetGridy();
  //new pat
  TGraphErrors *gr_pip1 = new TGraphErrors(m_bins, m_xcen, m_pip_eff1, m_xerr, m_pip_err1);
  gr_pip1->SetMarkerColor(kBlack);
  gr_pip1->SetMarkerStyle(kFullCircle);
  gr_pip1->SetMarkerSize(markerSize);

  TGraphErrors *gr_pim1 = new TGraphErrors(m_bins, m_xcen, m_pim_eff1, m_xerr, m_pim_err1);
  gr_pim1->SetMarkerColor(kBlack);
  gr_pim1->SetMarkerStyle(kOpenCircle);
  gr_pim1->SetMarkerSize(markerSize);
  gr_pim1->Draw("P");

  //TPad pad = c1->GetPad();
  //pad->GetXaxis()->SetTitle("Transverse momentum (GeV)");
  //pad->GetYaxis()->SetTitle("Efficiency");

  //c1->cd(3);
  //c1->DrawFrame(ax[N][0],ax[N][1],ax[N][2],ax[N][3]);
  //gr_pip1->Draw("P");
  //gr_pip2->Draw("P");


  TLegend* legeff = new TLegend(0.89,0.6,0.3,0.2);
  legeff->AddEntry(gr_pim1,"#pi-, PAT 652","p");
  legeff->SetFillColor(kWhite);
  legeff->SetLineColor(kWhite);
  legeff->Draw();
  if(0==N) h_frame->GetXaxis()->SetTitle("transverse momentum (GeV)");
  if(1==N) h_frame->GetXaxis()->SetTitle("phi");
  if(2==N) h_frame->GetXaxis()->SetTitle("cos(theta)");
  h_frame->GetYaxis()->SetTitle("efficiency");
  h_frame->SetTitle("Soft pion tracking effciency");
  c1->Update();
}
