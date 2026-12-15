import copy
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RUNNER = ROOT / "build/Subanalysis/CPFit/cpfit_standalone"
SCANNER = ROOT / "Subanalysis/CPFit/app/scan_cuts.py"


class CPFitStandaloneTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.path = Path(cls.temp.name)
        macro = ROOT / "tests/cpfit_test_data.C"
        subprocess.run(["root", "-n", "-l", "-b", "-q",
                        '{}("{}")'.format(macro, cls.path)], check=True)
        shutil.copyfile(str(cls.path / "events.root"), str(cls.path / "events2.root"))
        cls.config = json.loads((ROOT / "Subanalysis/CPFit/config/config.json").read_text())
        cls.config["deltaT"].update(rangeX=[-3.0, 3.0], xRangeDisplay=[-3.0, 3.0], resolution=1.0)
        cls.config["eventWeights"]["apply"] = dict.fromkeys(cls.config["eventWeights"]["apply"], False)
        cls.config["eventWeights"]["propagateSignalCorrectionErrors"] = False
        cls.config["eventWeights"]["crossChannelMeanWeights"] = {
            "threePi0FromKsPm": False,
            "semileptonicFromKs00": False,
        }
        cls.config["eventWeights"]["signalMaxRelativeError"] = 0.0
        cls.config["signalNormalizationInRangeOnly"] = False
        for name, component in cls.config["eventWeights"]["signalComponents"].items():
            component["enabled"] = name in ("ks_pm", "kl_pm")
            component["correctionFile"] = str(cls.path / "signal.root")
            component["correctionHistogram"] = "{}_weights".format(name)
            component["correctionSpline"] = "{}_correction_spline".format(name)
            component["useCorrectionSpline"] = False
            component["useCorrectionBin"] = False
            component["ratioFile"] = str(cls.path / "signal_ratios.root")
            component["ratioSpline"] = "spline_1" if name.startswith("ks_") else "spline_2"
        cls.config["regenerationShapeCorrection"]["weightFunctionsFile"] = str(cls.path / "regen.root")
        for cut in cls.config["cuts"].values():
            cut["enabled"] = False
        for name, parameter in cls.config["parameterSettings"].items():
            parameter["fixed"] = name != "A_signal"
        cls.config["fitSettings"]["printLevel"] = 0
        cls.sequence = 0

    @classmethod
    def tearDownClass(cls):
        cls.temp.cleanup()

    def run_fit(self, config, files=1, expected=0, include_output=False):
        type(self).sequence += 1
        stem = self.path / ("run_{}".format(self.sequence))
        config_path = stem.with_suffix(".json")
        output_path = self.path / (stem.name + "_result.json")
        config_path.write_text(json.dumps(config))
        command = [str(RUNNER), str(config_path), str(output_path), "analysis"]
        command.append(str(self.path / "events.root"))
        if files == 2:
            command.append(str(self.path / "events2.root"))
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                universal_newlines=True)
        self.assertEqual(result.returncode, expected, result.stdout)
        if expected != 0:
            return result.stdout
        parsed = json.loads(output_path.read_text())
        return (parsed, result.stdout) if include_output else parsed

    def test_chain_and_ellipse_selection(self):
        nominal = self.run_fit(self.config, files=2)
        self.assertEqual(nominal["channels"]["Data"]["selected"], 1680)
        self.assertEqual(nominal["channels"]["Signal"]["selected"], 1120)
        self.assertEqual(nominal["channels"]["Other"]["selected"], 112)
        self.assertEqual(nominal["channels"]["MC sum"]["selected"], 1680)
        self.assertGreater(nominal["physicsConstants"]["mK0"], 490)
        config = copy.deepcopy(self.config)
        config["cuts"]["ellipse"]["enabled"] = True
        selected = self.run_fit(config, files=2)
        self.assertEqual(selected["channels"]["Data"]["selected"], 840)
        self.assertEqual(selected["channels"]["Signal"]["selected"], 560)

    def test_independent_weights_and_regeneration_veto(self):
        baseline = self.run_fit(self.config)
        for key, channel, factor in [
            ("signal", "Signal", 0.96),
            ("semileptonic", "Semileptonic", self.config["eventWeights"]["semileptonic"]),
            ("threePi0", "3pi0", self.config["eventWeights"]["threePi0"]),
            ("regeneration", "Regeneration", 0.8),
        ]:
            config = copy.deepcopy(self.config)
            config["eventWeights"]["apply"][key] = True
            if key == "signal":
                config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
            result = self.run_fit(config)
            if key == "signal":
                self.assertAlmostEqual(result["signalWeights"]["sum"], 560 * factor * 1.1)
            else:
                ratio = (result["channels"][channel]["fittedIntegral"] /
                         baseline["channels"][channel]["fittedIntegral"])
                self.assertAlmostEqual(ratio, factor)
        config = copy.deepcopy(self.config)
        veto = config["regenerationExclusion"]
        veto.update(enabled=True, beamPipeBoundary=0.0, sigmaMultiplier=1.5)
        veto["spherical"].update(meanCharged=4.8, meanNeutral=4.8, sigmaCharged=1.0, sigmaNeutral=1.0)
        result = self.run_fit(config)
        self.assertEqual(result["channels"]["Regeneration"]["selected"], 0)
        self.assertEqual(result["channels"]["Data"]["selected"], 840)

    def test_signal_weight_relative_error_cut(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        config["eventWeights"]["signalMaxRelativeError"] = 0.1
        weights = self.run_fit(config)["signalWeights"]
        replaced = weights["largeRelativeErrorReplaced"]
        self.assertGreater(replaced, 0)
        self.assertLess(replaced, 560)
        self.assertEqual(weights["largeRelativeErrorReplacedByComponent"]["ks_pm"], replaced)
        self.assertAlmostEqual(weights["sum"], (560 - replaced) * 0.96 * 1.1 + replaced * 1.1)

    def test_signal_weight_error_replaces_only_the_affected_component(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalMaxRelativeError"] = 0.1
        weights = self.run_fit(config)["signalWeights"]
        replaced = weights["largeRelativeErrorReplaced"]
        self.assertGreater(replaced, 0)
        self.assertLess(replaced, 560)
        self.assertEqual(weights["largeRelativeErrorReplacedByComponent"]["ks_pm"], replaced)
        self.assertNotIn("kl_pm", weights["largeRelativeErrorReplacedByComponent"])
        nominal_component_sum = 0.96 * 1.1 + 0.8 * 0.6
        substituted_component_sum = 1.1 + 0.8 * 0.6
        self.assertAlmostEqual(
            weights["sum"], (560 - replaced) * nominal_component_sum + replaced * substituted_component_sum)

    def test_signal_weight_plots_and_delta_t_profile(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalMaxRelativeError"] = 0.1
        config["diagnostics"]["signalWeightPlots"] = {
            "enabled": True, "weightBins": 40, "deltaTBins": 6}
        result = self.run_fit(config)
        without_plots = copy.deepcopy(config)
        without_plots["diagnostics"]["signalWeightPlots"]["enabled"] = False
        baseline = self.run_fit(without_plots)
        self.assertNotIn("plots", baseline["signalWeights"])
        self.assertAlmostEqual(result["signalWeights"]["sum"], baseline["signalWeights"]["sum"])
        self.assertAlmostEqual(result["fit"]["chi2"], baseline["fit"]["chi2"])
        plots = result["signalWeights"]["plots"]
        for path in plots.values():
            self.assertGreater(Path(path).stat().st_size, 0)
        expected_mean = result["signalWeights"]["mean"]
        replaced = result["signalWeights"]["largeRelativeErrorReplaced"]
        pm_mean = ((560 - replaced) * (0.96 * 1.1 + 0.8 * 0.6) +
                   replaced * (1.1 + 0.8 * 0.6)) / 560
        code = """
        TFile f(%s, "READ");
        auto total = static_cast<TH1*>(f.Get("signal_weight_total"));
        auto pm = static_cast<TH1*>(f.Get("signal_weight_pm"));
        auto zeroZero = static_cast<TH1*>(f.Get("signal_weight_00"));
        auto fallback = static_cast<TH1*>(f.Get("signal_weight_fallback"));
        auto h2 = static_cast<TH2*>(f.Get("signal_weight_vs_dt"));
        auto p = static_cast<TProfile*>(f.Get("signal_weight_mean_vs_dt"));
        if (!total || !pm || !zeroZero || !fallback || !h2 || !p ||
            total->GetEntries() != 560 || h2->GetEntries() != 560 || p->GetEntries() != 560 ||
            std::abs(total->GetMean() - %r) > 1e-8 ||
            std::abs(pm->GetMean() - %r) > 1e-8 ||
            std::abs(zeroZero->GetMean() - 1.0) > 1e-8 ||
            std::abs(fallback->GetMean()) > 1e-8 ||
            std::abs(p->GetBinContent(1) - (0.96 * 1.1 + 0.48)) > 1e-8 ||
            std::abs(p->GetBinContent(6) - (1.1 + 0.48)) > 1e-8)
          gSystem->Exit(1);
        gSystem->Exit(0);
        """ % (json.dumps(plots["root"]), expected_mean, pm_mean)
        subprocess.run(["root", "-n", "-l", "-b", "-q", "-e", code], check=True)

        config["eventWeights"]["apply"]["signal"] = False
        fallback_result = self.run_fit(config)
        fallback_root = fallback_result["signalWeights"]["plots"]["root"]
        code = """
        TFile f(%s, "READ");
        auto pm = static_cast<TH1*>(f.Get("signal_weight_pm"));
        auto zeroZero = static_cast<TH1*>(f.Get("signal_weight_00"));
        auto fallback = static_cast<TH1*>(f.Get("signal_weight_fallback"));
        if (!pm || !zeroZero || !fallback || pm->GetEntries() != 560 ||
            pm->GetMean() != 0 || zeroZero->GetMean() != 0 ||
            std::abs(fallback->GetMean() - 1.0) > 1e-8)
          gSystem->Exit(1);
        gSystem->Exit(0);
        """ % json.dumps(fallback_root)
        subprocess.run(["root", "-n", "-l", "-b", "-q", "-e", code], check=True)

    def test_cross_channel_weights_use_each_channel_kinematics(self):
        baseline_config = copy.deepcopy(self.config)
        baseline_config["eventWeights"]["apply"]["threePi0"] = True
        baseline_config["eventWeights"]["apply"]["semileptonic"] = True
        baseline = self.run_fit(baseline_config)

        ks_pm_config = copy.deepcopy(baseline_config)
        ks_pm_config["eventWeights"]["crossChannelMeanWeights"]["threePi0FromKsPm"] = True
        ks_pm = self.run_fit(ks_pm_config)
        ks_pm_mean = 1.0
        self.assertAlmostEqual(ks_pm["crossChannelMeanWeights"]["values"]["threePi0FromKsPm"], ks_pm_mean)
        self.assertAlmostEqual(
            ks_pm["channels"]["3pi0"]["fittedIntegral"] / baseline["channels"]["3pi0"]["fittedIntegral"],
            ks_pm_mean)
        self.assertAlmostEqual(
            ks_pm["channels"]["Semileptonic"]["fittedIntegral"],
            baseline["channels"]["Semileptonic"]["fittedIntegral"])

        ks_00_config = copy.deepcopy(baseline_config)
        ks_00_config["eventWeights"]["crossChannelMeanWeights"]["semileptonicFromKs00"] = True
        ks_00 = self.run_fit(ks_00_config)
        ks_00_mean = 0.7 * 1.05
        self.assertAlmostEqual(
            ks_00["crossChannelMeanWeights"]["values"]["semileptonicFromKs00"], ks_00_mean)
        self.assertAlmostEqual(
            ks_00["channels"]["Semileptonic"]["fittedIntegral"] /
            baseline["channels"]["Semileptonic"]["fittedIntegral"],
            ks_00_mean)
        self.assertAlmostEqual(
            ks_00["channels"]["3pi0"]["fittedIntegral"],
            baseline["channels"]["3pi0"]["fittedIntegral"])

    def test_signal_component_weight_composition(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalMaxRelativeError"] = 0.0
        combined = self.run_fit(config)["signalWeights"]["sum"]
        self.assertAlmostEqual(combined, 560 * (0.96 * 1.1 + 0.8 * 0.6))

        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        ks_only = self.run_fit(config)["signalWeights"]["sum"]
        self.assertAlmostEqual(ks_only, 560 * 0.96 * 1.1)

        config["eventWeights"]["signalComponents"]["ks_pm"]["enabled"] = False
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        no_components = self.run_fit(config)["signalWeights"]["sum"]
        self.assertAlmostEqual(no_components, 560.0)

        config["eventWeights"]["signalComponents"]["ks_00"].update(
            enabled=True, correctionFile="", correctionHistogram="", ratioFile="", ratioSpline="")
        self.assertIn("incomplete ROOT object configuration: ks_00", self.run_fit(config, expected=1))

    def test_signal_weight_is_product_of_independent_decay_modes(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalMaxRelativeError"] = 0.0
        config["eventWeights"]["signalComponents"]["ks_00"].update(
            enabled=True,
            correctionFile=str(self.path / "signal.root"),
            correctionHistogram="ks_00_weights",
            correctionSpline="ks_00_correction_spline",
            useCorrectionSpline=False,
            ratioFile=str(self.path / "signal_ratios.root"),
            ratioSpline="spline_1")
        weights = self.run_fit(config)["signalWeights"]
        charged_mode = 0.96 * 1.1 + 0.8 * 0.6
        neutral_mode = 0.7 * 1.1
        self.assertAlmostEqual(weights["sum"], 560 * charged_mode * neutral_mode)

    def test_signal_correction_can_use_configured_spline(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalMaxRelativeError"] = 0.0
        config["eventWeights"]["signalComponents"]["ks_pm"]["useCorrectionSpline"] = True
        config["eventWeights"]["signalComponents"]["kl_pm"]["useCorrectionSpline"] = True
        weights = self.run_fit(config)["signalWeights"]
        self.assertAlmostEqual(weights["sum"], 560 * (1.1 * 0.5 + 0.6 * 0.4))

        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        config["eventWeights"]["signalMaxRelativeError"] = 0.1
        weights = self.run_fit(config)["signalWeights"]
        replaced = weights["largeRelativeErrorReplaced"]
        self.assertGreater(replaced, 0)
        self.assertAlmostEqual(weights["sum"], (560 - replaced) * 1.1 * 0.5 + replaced * 1.1)

    def test_signal_correction_bin_lookup(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        component = config["eventWeights"]["signalComponents"]["ks_pm"]
        component.update(correctionHistogram="shape_weights", ratioFile="",
                         useCorrectionSpline=False, useCorrectionBin=True)
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        binned = self.run_fit(config)
        bins = [int((-2.57 + i * (5.14 / 6)) + 5) + 1 for i in range(7)]
        expected = 80 * sum(0.6 + 0.07 * bin_number for bin_number in bins)
        self.assertAlmostEqual(binned["signalWeights"]["sum"], expected)

        component["useCorrectionBin"] = False
        interpolated = self.run_fit(config)
        self.assertNotAlmostEqual(binned["signalWeights"]["sum"],
                                  interpolated["signalWeights"]["sum"], places=5)

        component["useCorrectionBin"] = True
        component["useCorrectionSpline"] = True
        self.assertIn("cannot use both spline and bin", self.run_fit(config, expected=1))

    def test_invalid_signal_correction_bins_are_reported_and_not_propagated(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalMaxRelativeError"] = 0.1
        component = config["eventWeights"]["signalComponents"]["ks_pm"]
        component.update(correctionHistogram="invalid_weights", ratioFile="",
                         useCorrectionSpline=False, useCorrectionBin=True)
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        baseline, output = self.run_fit(config, include_output=True)
        self.assertIn("WARNING: Signal correction ks_pm replaced by 1: invalidBinContent=400", output)
        for propagated, limit in ((False, 0.1), (True, 0.1), (True, 0.0)):
            with self.subTest(propagated=propagated, limit=limit):
                config["eventWeights"]["propagateSignalCorrectionErrors"] = propagated
                config["eventWeights"]["signalMaxRelativeError"] = limit
                result = self.run_fit(config)
                self.assertAlmostEqual(result["signalWeights"]["sum"], 480 + 80 * 0.75)
                self.assertEqual(
                    result["signalWeights"]["invalidCorrectionReplacedByComponent"]["ks_pm"],
                    {"invalidBinContent": 400, "invalidBinError": 80})
                self.assertAlmostEqual(result["fit"]["chi2"], baseline["fit"]["chi2"], places=8)
        config["eventWeights"]["propagateSignalCorrectionErrors"] = False
        config["eventWeights"]["signalMaxRelativeError"] = 0.1
        component["ratioFile"] = str(self.path / "signal_ratios.root")
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = True
        combined = self.run_fit(config)
        self.assertAlmostEqual(combined["signalWeights"]["sum"],
                               (480 + 80 * 0.75) * 1.1 + 560 * 0.8 * 0.6)

    def test_signal_bin_lookup_reports_out_of_range(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        component = config["eventWeights"]["signalComponents"]["ks_pm"]
        component.update(correctionHistogram="narrow_weights", ratioFile="",
                         useCorrectionSpline=False, useCorrectionBin=True)
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        result = self.run_fit(config)
        self.assertAlmostEqual(result["signalWeights"]["sum"], 320 + 240 * 0.8)
        self.assertEqual(
            result["signalWeights"]["invalidCorrectionReplacedByComponent"]["ks_pm"],
            {"outsideHistogram": 320})

    def test_invalid_cross_channel_corrections_are_counted_once(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["signalMaxRelativeError"] = 0.1
        config["eventWeights"]["crossChannelMeanWeights"]["threePi0FromKsPm"] = True
        component = config["eventWeights"]["signalComponents"]["ks_pm"]
        component.update(correctionHistogram="invalid_weights", ratioFile="",
                         useCorrectionSpline=False, useCorrectionBin=True)
        result = self.run_fit(config)
        self.assertAlmostEqual(
            result["crossChannelMeanWeights"]["values"]["threePi0FromKsPm"], (6 + 0.75) / 7)
        self.assertEqual(
            result["crossChannelMeanWeights"]["invalidCorrectionReplacedByComponent"]["ks_pm"],
            {"invalidBinContent": 40, "invalidBinError": 8})

    def test_signal_correction_covariance_matches_finite_difference(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["propagateSignalCorrectionErrors"] = True
        component = config["eventWeights"]["signalComponents"]["ks_pm"]
        component.update(correctionHistogram="shape_weights", ratioFile="",
                         useCorrectionSpline=False, useCorrectionBin=True)
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        neutral = config["eventWeights"]["signalComponents"]["ks_00"]
        neutral.update(enabled=True, correctionHistogram="shape_weights", ratioFile="",
                       useCorrectionSpline=False, useCorrectionBin=True)
        config["parameterSettings"]["A_signal"]["fixed"] = True
        config["parameterSettings"]["A_omega"]["fixed"] = False

        for in_range in (False, True):
            with self.subTest(normalization_in_range=in_range):
                config["signalNormalizationInRangeOnly"] = in_range
                config["deltaT"]["rangeX"] = [-1.0, 1.0]
                config["deltaT"]["xRangeDisplay"] = [-1.0, 1.0]
                nominal = self.run_fit(config)
                for name in ("correction", "errors"):
                    self.assertGreater(Path(nominal["signalCorrectionUncertainty"][name]).stat().st_size, 0)
                without_propagation = copy.deepcopy(config)
                without_propagation["eventWeights"]["propagateSignalCorrectionErrors"] = False
                unpropagated = self.run_fit(without_propagation)
                self.assertNotAlmostEqual(nominal["fit"]["chi2"],
                                          unpropagated["fit"]["chi2"], places=6)
                outputs = [nominal["signalCorrectionUncertainty"]["root"]]
                for sign in (-1, 1):
                    shifted = self.path / ("shift_{}_{}.root".format(in_range, sign))
                    shutil.copyfile(str(self.path / "signal.root"), str(shifted))
                    code = """
                    TFile f(%s, "UPDATE");
                    auto h = static_cast<TH1*>(f.Get("shape_weights"));
                    h->SetBinContent(6, h->GetBinContent(6) + %r);
                    h->Write("", TObject::kOverwrite);
                    f.Close();
                    gSystem->Exit(0);
                    """ % (json.dumps(str(shifted)), sign * 1e-4)
                    subprocess.run(["root", "-n", "-l", "-b", "-q", "-e", code], check=True)
                    component["correctionFile"] = str(shifted)
                    neutral["correctionFile"] = str(shifted)
                    outputs.append(self.run_fit(config)["signalCorrectionUncertainty"]["root"])
                component["correctionFile"] = str(self.path / "signal.root")
                neutral["correctionFile"] = str(self.path / "signal.root")

                code = """
                TFile nominal(%s), minus(%s), plus(%s);
                auto covariance = static_cast<TH2*>(nominal.Get("signal_correction_covariance"));
                auto hn = static_cast<TH1*>(nominal.Get("signal_corrected"));
                auto hm = static_cast<TH1*>(minus.Get("signal_corrected"));
                auto hp = static_cast<TH1*>(plus.Get("signal_corrected"));
                auto sum = static_cast<TH1*>(nominal.Get("signal_correction_sum"));
                auto sumMinus = static_cast<TH1*>(minus.Get("signal_correction_sum"));
                auto sumPlus = static_cast<TH1*>(plus.Get("signal_correction_sum"));
                auto mean = static_cast<TH1*>(nominal.Get("signal_correction_mean"));
                auto stat = static_cast<TH1*>(nominal.Get("signal_correction_sum_stat_error"));
                auto corr = static_cast<TH1*>(nominal.Get("signal_correction_sum_correction_error"));
                auto total = static_cast<TH1*>(nominal.Get("signal_correction_sum_total_error"));
                auto entries = static_cast<TH1*>(nominal.Get("signal_correction_entries"));
                auto distribution = static_cast<TH1*>(nominal.Get("signal_correction_sum_error_distribution"));
                if (!covariance || !hn || !hm || !hp || !sum || !sumMinus || !sumPlus ||
                    !mean || !stat || !corr || !total || !entries || !distribution) gSystem->Exit(1);
                const double factor = 1.02 * 1.02;
                const double expectedStat = std::sqrt(80.0) * factor;
                const double expectedCorr = 80.0 * 2.0 * 1.02 * 0.2;
                if (std::abs(sum->GetBinContent(1) - 80.0 * 0.95 * 0.95) > 1e-8 ||
                    std::abs(sum->GetBinContent(2) - 80.0 * factor) > 1e-8 ||
                    std::abs(mean->GetBinContent(2) - factor) > 1e-8 ||
                    std::abs(mean->GetBinError(2) - expectedCorr / 80.0) > 1e-8 ||
                    std::abs(stat->GetBinContent(2) - expectedStat) > 1e-8 ||
                    std::abs(corr->GetBinContent(2) - expectedCorr) > 1e-8 ||
                    std::abs(total->GetBinContent(2) - std::hypot(expectedStat, expectedCorr)) > 1e-8 ||
                    std::abs(sum->GetBinError(2) - total->GetBinContent(2)) > 1e-8 ||
                    entries->GetBinContent(0) != 160 || entries->GetBinContent(4) != 160 ||
                    distribution->GetEntries() != 3) gSystem->Exit(4);
                for (int i = 1; i <= sum->GetNbinsX(); ++i) {
                  const double derivative = (sumPlus->GetBinContent(i) - sumMinus->GetBinContent(i)) / 0.0002;
                  if (std::abs(corr->GetBinContent(i) - std::abs(derivative) * 0.2) > 1e-6)
                    gSystem->Exit(5);
                }
                double maxExpected = 0.0;
                for (int i = 1; i <= hn->GetNbinsX(); ++i)
                  for (int j = 1; j <= hn->GetNbinsX(); ++j) {
                    const double di = (hp->GetBinContent(i) - hm->GetBinContent(i)) / 0.0002;
                    const double dj = (hp->GetBinContent(j) - hm->GetBinContent(j)) / 0.0002;
                    const double expected = di * dj * 0.2 * 0.2;
                    const double actual = covariance->GetBinContent(i, j);
                    maxExpected = std::max(maxExpected, std::abs(expected));
                    if (std::abs(actual - expected) > 1e-5 * std::max(1.0, std::abs(expected)))
                      gSystem->Exit(2);
                  }
                if (maxExpected <= 1e-8 ||
                    std::abs(covariance->GetBinContent(1, 2)) <= 1e-8) gSystem->Exit(3);
                gSystem->Exit(0);
                """ % tuple(json.dumps(path) for path in outputs)
                subprocess.run(["root", "-n", "-l", "-b", "-q", "-e", code], check=True)

    def test_zero_signal_correction_errors_preserve_fit(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        component = config["eventWeights"]["signalComponents"]["ks_pm"]
        component.update(correctionHistogram="shape_zero_weights", ratioFile="",
                         useCorrectionSpline=False, useCorrectionBin=True)
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        baseline = self.run_fit(config)
        config["eventWeights"]["propagateSignalCorrectionErrors"] = True
        propagated = self.run_fit(config)
        self.assertAlmostEqual(baseline["fit"]["chi2"], propagated["fit"]["chi2"], places=8)
        self.assertAlmostEqual(baseline["fit"]["parameters"]["A_signal"]["value"],
                               propagated["fit"]["parameters"]["A_signal"]["value"], places=8)
        self.assertAlmostEqual(baseline["fit"]["parameters"]["A_signal"]["error"],
                               propagated["fit"]["parameters"]["A_signal"]["error"], places=8)

    def test_substituted_signal_correction_has_no_derivative(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalMaxRelativeError"] = 0.1
        component = config["eventWeights"]["signalComponents"]["ks_pm"]
        component.update(correctionHistogram="shape_weights", ratioFile="",
                         useCorrectionSpline=False, useCorrectionBin=True)
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        baseline = self.run_fit(config)
        self.assertGreater(baseline["signalWeights"]["largeRelativeErrorReplaced"], 0)
        config["eventWeights"]["propagateSignalCorrectionErrors"] = True
        propagated = self.run_fit(config)
        self.assertAlmostEqual(baseline["fit"]["chi2"], propagated["fit"]["chi2"], places=8)

    def test_signal_correction_covariance_rejects_unsupported_inputs(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["propagateSignalCorrectionErrors"] = True
        self.assertIn("requires bin lookup", self.run_fit(config, expected=1))
        for component in config["eventWeights"]["signalComponents"].values():
            component["useCorrectionBin"] = True
        config["eventWeights"]["crossChannelMeanWeights"]["threePi0FromKsPm"] = True
        self.assertIn("does not yet support cross-channel mean weights",
                      self.run_fit(config, expected=1))

    def test_signal_correction_spline_outside_domain_uses_unity(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalMaxRelativeError"] = 0.0
        config["eventWeights"]["signalComponents"]["ks_pm"]["useCorrectionSpline"] = True
        config["eventWeights"]["signalComponents"]["ks_pm"]["correctionSpline"] = \
            "ks_pm_narrow_correction_spline"
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        weights = self.run_fit(config)["signalWeights"]
        self.assertAlmostEqual(weights["sum"], 240 * 1.1 * 0.5 + 320 * 1.1)

    def test_signal_component_without_ratio_uses_unity_factor(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["eventWeights"]["signalComponents"]["ks_pm"]["ratioFile"] = ""
        config["eventWeights"]["signalComponents"]["ks_pm"].pop("ratioSpline")
        config["eventWeights"]["signalComponents"]["kl_pm"]["enabled"] = False
        weights = self.run_fit(config)["signalWeights"]
        self.assertAlmostEqual(weights["sum"], 560 * 0.96)

        config["eventWeights"]["signalComponents"]["ks_pm"]["ratioFile"] = str(
            self.path / "signal_ratios.root")
        output = self.run_fit(config, expected=1)
        self.assertIn("Signal ratio spline name is missing for component: ks_pm", output)

    def test_luminosity_factor(self):
        base = copy.deepcopy(self.config)
        base["parameterSettings"]["A_signal"]["fixed"] = True
        base["parameterSettings"]["Re"]["fixed"] = False
        baseline = self.run_fit(base)
        config = copy.deepcopy(base)
        config["luminosityFactor"] = 2.0 * baseline["luminosityFactor"]
        result = self.run_fit(config)
        self.assertAlmostEqual(result["luminosityFactor"], 2.0 * baseline["luminosityFactor"])
        ratio = result["channels"]["Signal"]["fittedIntegral"] / baseline["channels"]["Signal"]["fittedIntegral"]
        self.assertAlmostEqual(ratio, 2.0)

    def test_signal_normalization_in_range_only(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["apply"]["signal"] = True
        config["parameterSettings"]["A_signal"]["fixed"] = True
        config["parameterSettings"]["Re"]["fixed"] = False
        config["deltaT"]["rangeX"] = [-1.0, 1.0]
        config["deltaT"]["xRangeDisplay"] = [-1.0, 1.0]
        full = self.run_fit(config)
        config["signalNormalizationInRangeOnly"] = True
        in_range = self.run_fit(config)
        self.assertTrue(in_range["signalNormalizationInRangeOnly"])
        self.assertLess(in_range["channels"]["Signal"]["fittedIntegral"],
                        full["channels"]["Signal"]["fittedIntegral"])

    def test_branching_ratio_correction_switch(self):
        base = copy.deepcopy(self.config)
        base["parameterSettings"]["A_signal"]["fixed"] = True
        base["parameterSettings"]["Re"]["fixed"] = False
        on = self.run_fit(base)
        self.assertTrue(all(on["branchingRatioCorrectionApplied"].values()))
        base["branchingRatioCorrection"] = {"Signal": False}
        partial = self.run_fit(base)
        self.assertFalse(partial["branchingRatioCorrectionApplied"]["Signal"])
        self.assertTrue(partial["branchingRatioCorrectionApplied"]["3pi0"])
        self.assertEqual(partial["branchingRatioCorrections"]["Signal"], 1.0)
        self.assertEqual(partial["branchingRatioCorrections"]["3pi0"], on["branchingRatioCorrections"]["3pi0"])
        base["branchingRatioCorrection"] = False
        off = self.run_fit(base)
        self.assertEqual(set(off["branchingRatioCorrections"].values()), {1.0})
        base["branchingRatioCorrection"] = {"Bogus": False}
        self.assertIn("Unknown channel", self.run_fit(base, expected=1))

    def test_diagnostics_profile(self):
        config = copy.deepcopy(self.config)
        config["diagnostics"] = {"profile": {"enabled": True, "points": 5, "nSigma": 2.0}}
        config["parameterSettings"]["A_bcg_group"].update(enabled=True, fixed=False)
        for name in ("A_three", "A_semileptonic", "A_other"):
            config["parameterSettings"][name]["enabled"] = False
        config["parameterSettings"]["A_signal"]["fixed"] = False
        diagnostics = self.run_fit(config)["diagnostics"]
        self.assertNotIn("error", diagnostics)
        self.assertIn("conditionNumber", diagnostics["degeneracy"])
        profile = diagnostics["profile"]
        self.assertTrue(profile)
        for scan in profile.values():
            self.assertEqual(len(scan), 5)
            self.assertGreater(max(point["deltaChi2"] for point in scan), -1e-3)

    def test_missing_regeneration_file(self):
        config = copy.deepcopy(self.config)
        config["eventWeights"]["signalComponents"]["ks_pm"]["correctionFile"] = str(self.path / "missing_signal.root")
        config["regenerationShapeCorrection"]["weightFunctionsFile"] = str(self.path / "missing.root")
        self.run_fit(config)
        config["eventWeights"]["apply"]["signal"] = True
        self.assertIn("Could not open signal correction file for ks_pm", self.run_fit(config, expected=1))
        config["eventWeights"]["apply"]["signal"] = False
        config["eventWeights"]["apply"]["regeneration"] = True
        self.assertIn("Could not open regeneration weight file", self.run_fit(config, expected=1))

    def test_existing_output_is_not_overwritten(self):
        config = self.path / "existing_config.json"
        output = self.path / "existing_result.json"
        config.write_text(json.dumps(self.config))
        output.write_text("keep")
        result = subprocess.run(
            [str(RUNNER), str(config), str(output), "analysis", str(self.path / "events.root")],
            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        self.assertEqual(result.returncode, 1)
        self.assertIn("Output file already exists", result.stdout)
        self.assertEqual(output.read_text(), "keep")

    def test_scan_records_failure(self):
        config_path = self.path / "scan_base.json"
        config_path.write_text(json.dumps(self.config))
        output = self.path / "scan"
        result = subprocess.run([
            "python3", str(SCANNER), "--runner", str(RUNNER), "--config", str(config_path),
            "--output-dir", str(output), "--tree", "analysis", "--key", "cuts.ellipse.nSigma",
            "--values", "[-1, 2.5]", str(self.path / "events.root"),
        ], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        self.assertEqual(result.returncode, 1, result.stdout)
        self.assertIn("Invalid ellipse", (output / "variant_000/run.log").read_text())
        self.assertTrue((output / "variant_001/result.json").is_file())
        self.assertTrue((output / "summary.csv").is_file())


if __name__ == "__main__":
    unittest.main()
