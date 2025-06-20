fitMassInv(){
  TChain* m_tree = new TChain("infmom");
  m_tree->Add("ana.root");

  Double_t m_min = 3.07;
  Double_t m_max = 3.14;
  TH1D* h1 = new TH1D("invMass","invMass",100,3.0,3.2);
  m_tree->Draw("invjpsi>>invMass","");

  Double_t par[5];
  TF1 *g    = new TF1("gaussion","gaus",m_min,m_max);
  g->SetRange(m_min,m_max);
  h1->Fit(g,"R");

}
