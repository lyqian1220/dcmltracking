#include <Riostream.h>
#ifndef __CINT__
#include <RooGlobalFunc.h>
#endif
#include <RooPolynomial.h>
#include <RooRealVar.h>
#include <RooDataSet.h>
#include <RooGaussian.h>
#include <RooChebychev.h>
#include <RooCBShape.h>
#include "RooHistPdf.h"
#include <RooAddPdf.h>
#include <RooFitResult.h>
#include <TCanvas.h>
#include <RooPlot.h>
using namespace RooFit;

fitMassRecoil(){
  TChain* m_tree = new TChain("infmom");
  m_tree->Add("ana.root");

  Double_t emin = 3.07;
  Double_t emax = 3.12;

  int m_bins = 100.;

  TH1D* h1 = new TH1D("recoilMass","recoilMass",m_bins,emin,emax);
  m_tree->Draw("recoil>>recoilMass","","goff");

  Double_t entry= m_tree->GetEntries();
  RooRealVar x("x"," recoiling mass of jpsi",emin,emax,"GeV");
  x.setBins(m_bins) ;
  //
  RooRealVar   mean0("mass0"   ,"energy            ", 3.097,emin,emax);
  RooRealVar   mean1("mass1"   ,"energy            ", 3.097,emin,emax);
  RooRealVar   sigm0("sigm0"   ,"energy Resolution ", 0.002,   0,  0.01);
  RooRealVar   sigm1("sigm1"   ,"energy Resolution ", 0.010,   0,  0.02);

  RooGaussian   sig0("signal0" ,"gauss",x,mean0,sigm0);
  RooGaussian   sig1("signal1" ,"gauss",x,mean0,sigm1);
  RooRealVar   frac("frac"     ,"frac of 1st gauss ",  0.90,0.,1.0);
  RooRealVar   fra1("fra1"     ,"frac of 1st gauss ",  0.01,0.,0.1);
  RooRealVar   fra2("fra2"     ,"frac of 1st gauss ",  0.01,0.,0.1);
  RooRealVar   fra3("fra3"     ,"frac of 1st gauss ",  0.01,0.,0.1);
  RooRealVar   fra4("fra4"     ,"frac of 1st gauss ",  0.01,0.,0.1);
  RooAddPdf  signal("signal"   ,"sig0+sig1",RooArgList(sig0,sig1),frac) ;
  //
  // Build Chebychev polynomial p.d.f.
  RooRealVar a0("a0","a0",  0.00, -1000., 1000.) ;
  RooRealVar a1("a1","a1",  0.00, -1000., 1000.) ;
  RooRealVar a2("a2","a2",  0.00, -1000., 1000.) ;
  RooRealVar a3("a3","a3",  0.00, -1000., 1000.) ;
  RooRealVar a4("a4","a4",  0.05, -1000., 1000.) ;
  RooChebychev bkg("bkg","Background",x,RooArgSet(a0,a1));//,a2,//,a3,a4)) ;
  //Sum the signal components into a composite signal p.d.f.
  RooRealVar nbkg ("nbkg" ,"number of background events,",entry*0.01 , 0.00*entry , entry*1.0) ;
  RooRealVar nsig ("nsig" ,"number of signal events"     ,entry*0.90 , 0.00*entry , entry*1.0) ;
  RooAddPdf  model("model","signal+bkg",RooArgList(bkg,signal),RooArgList(nbkg,nsig)) ;
  //get data
  RooDataHist data("recoil","recoiling mass of Jpsi",x,recoilMass);
  //
  //Fit and plot
  RooFitResult* fitstatus = model.fitTo(data,Verbose(kFALSE),Extended(),Save(),PrintLevel(-1)) ;
  //
  RooPlot* xframe1 = x.frame() ;
  xframe1->SetTitleOffset(1.10, "X");
  xframe1->SetTitleOffset(1.65, "Y");
  xframe1->SetTitle(0);
  xframe1->GetXaxis()->SetNdivisions(404);
  xframe1->GetYaxis()->SetNdivisions(406);
  xframe1->GetXaxis()->SetLabelFont(22);
  xframe1->GetYaxis()->SetLabelFont(22);
  xframe1->GetXaxis()->SetTitleFont(22);
  xframe1->GetYaxis()->SetTitleFont(22);
  //   xframe1->SetMinimum(100);
  data.plotOn(xframe1) ;
  model.paramOn(xframe1,Parameters(RooArgSet(nsig,nbkg,mean0,sigm0,sigm1,frac)),Layout(0.63,0.9,0.9),Format("N",AutoPrecision(1)));
  model.plotOn( xframe1,Components("bkg")   , LineColor(kBlue),LineStyle(kDashed)) ;
  model.plotOn( xframe1,Components("signal"), LineColor(kRed) ,LineStyle(kDashed)) ;
  model.plotOn( xframe1);

  double mySig,mySig1 = 999.;
  //RooArgSet *paramList = model.getParameters(data2) ;
  //paramList->Print("v");
  double mysig0 = sigm0.getVal();
  double mysig1 = sigm1.getVal();
  double myfrac = frac.getVal();
  mySig = sqrt(myfrac*mysig0*mysig0+(1-myfrac)*mysig1*mysig1);
  mySig1 = myfrac*mysig0+(1-myfrac)*mysig1;
  std::cout<<"sigma_all= "<<mySig<<" sigma_all_bak="<<mySig1<<  std::endl;



  TCanvas *c1 =new TCanvas("sig","recoiling mass",1000,600) ;
  c1->SetFillColor(0) ;
  c1->SetBorderMode(0);
  c1->SetBorderSize(2);
  c1->SetTickx(1);
  c1->SetTicky(1);
  c1->SetFrameBorderMode(0);
  c1->SetFrameBorderMode(0);
  c1->SetLeftMargin(0.24);
  c1->SetBottomMargin(0.12);
  xframe1->Draw() ;


  TPaveText* pt = new TPaveText(0.55,0.5,0.3,0.7,"brNDC");
  char sigma_all[40];
  sprintf(sigma_all,"#sigma=%1.2fMeV",mySig*1000.);
  pt->SetFillColor(10);
  pt->SetTextAlign(22);
  pt->SetBorderSize(0);
  pt->SetTextFont(22);
  pt->AddText(sigma_all);
  pt->SetX1NDC(0.8);
  pt->SetY1NDC(0.8);
  pt->Draw();



  c1->Update();

  c1->Print("recoil.eps");
  delete c1;
}
