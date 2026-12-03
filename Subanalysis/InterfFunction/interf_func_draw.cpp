#include <TCanvas.h>
#include <TF1.h>
#include <TStyle.h>
#include <TAxis.h>
#include <TMath.h>
#include <TLegend.h>
#include <interference.h>
#include <ErrorLogs.h>

#include <const.h>

int main()
{
    ErrorHandling::ErrorLogs logger("log/");
    KLOE::setGlobalStyle();
    Utils::InitializeVariables(logger);

    TCanvas *canva = new TCanvas("", "", 750, 750);
    canva->SetMargin(0.15, 0.15, 0.15, 0.1);
    canva->SetLogy(1);    
    KLOE::interference interf;

    auto fitFunction = [&interf](Double_t *x, Double_t *) {
        return interf.double_exponential(x[0]); // używa domyślnego check=1
    };

    TF1 *func_with_im = new TF1(
        "Interference function2", fitFunction, -300.0, 300.0, 0);

    canva->SetGrid(1, 1);

    gStyle->SetGridStyle(3);
    gStyle->SetGridWidth(2);

    func_with_im->SetNpx(1E4);
    func_with_im->SetLineColor(kBlack);
    func_with_im->SetLineWidth(3);

    func_with_im->SetTitle("");

    func_with_im->GetYaxis()->SetRangeUser(1E-7, 1E-4);
    func_with_im->GetYaxis()->SetTitle("I [-]");

    func_with_im->GetXaxis()->SetTitle("#Deltat [#tau_{S}]");

    func_with_im->Draw();

    canva->Print("interf_func" + Paths::ext_img);
}