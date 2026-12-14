#include <ErrorLogs.h>
#include <KinFitter.h>
#include <uncertainties.h>
#include <reconstructor.h>

#include <pmDoubleKinFit.h>

namespace KLOE
{
	PMDoubleKinFit::PMDoubleKinFit(Int_t N_free, Int_t N_const, Int_t M, Int_t loopcount, Double_t chiSqrStep, ErrorHandling::ErrorLogs &logger) : KinFitter("PMDouble", N_free, N_const, M, 0, loopcount, chiSqrStep, logger), _V(N_free + N_const, N_free + N_const), _D(M, N_free + N_const), _D_T(N_free + N_const, M), _V_final(N_free + N_const, N_free + N_const), _V_aux(N_free + N_const, N_free + N_const), _V_min(N_free + N_const, N_free + N_const), _Aux(M, M), _V_invert(N_free, N_free), _V_init(N_free + N_const, N_free + N_const), _X(N_free + N_const), _C(M), _X_final(N_free + N_const), _L(M), _CORR(N_free + N_const), _X_init(N_free + N_const), _X_min(N_free + N_const), _C_min(M), _L_min(M), _C_aux(M), _L_aux(M), _X_init_min(N_free + N_const), _X_init_aux(N_free + N_const), _Param(N_free + N_const), _Errors(N_free + N_const)
	{

		_ipFit.resize(3);
		_KchrecKSFit.resize(10);
		_KchboostKSFit.resize(10);

		for (Int_t i = 0; i < 2; i++)
			_trkKSFit[i].resize(4);

    _KchrecKLFit.resize(10);
		_KchboostKLFit.resize(10);

		for (Int_t i = 0; i < 2; i++)
			_trkKLFit[i].resize(4);

		KinFitter::ConstraintSet(std::vector<std::string>
                             {"energyconsvlab",
                              "pxconsvlab",
                              "pyconsvlab",
                              "pzconsvlab",
								              "minvconsvkaonks",
								              "minvconsvkaonkl"});

		gErrorIgnoreLevel = 6001;
	}

	PMDoubleKinFit::~PMDoubleKinFit()
	{
	}

	ErrorHandling::ErrorCodes PMDoubleKinFit::Reconstruct()
	{
		_CHISQRMIN = 999999.;
		_isConverged = 0;

		Bool_t cond_tot = 1;

		if (cond_tot)
		{
			try
			{
				_offset = 0;

				for (Int_t i = 0; i < 3; i++)
				{
					_Param[_offset + i] = _chargedVtx[i];
					_Errors[_offset + i] = _chargedVtxErr[i];
				}

				_offset = 3;

				for (Int_t i = 0; i < 2; i++)
				{
					_Param[_offset + i * 3] = _trackKSParameters[i][0];
					_Param[_offset + i * 3 + 1] = _trackKSParameters[i][1];
					_Param[_offset + i * 3 + 2] = _trackKSParameters[i][2];

					_Errors[_offset + i * 3] = _trackKSParametersErr[i][0];
					_Errors[_offset + i * 3 + 1] = _trackKSParametersErr[i][1];
					_Errors[_offset + i * 3 + 2] = _trackKSParametersErr[i][2];
				}

				_offset += 6;

				for (Int_t i = 0; i < 2; i++)
				{
					_Param[_offset + i * 3] = _trackKLParameters[i][0];
					_Param[_offset + i * 3 + 1] = _trackKLParameters[i][1];
					_Param[_offset + i * 3 + 2] = _trackKLParameters[i][2];

					_Errors[_offset + i * 3] = _trackKLParametersErr[i][0];
					_Errors[_offset + i * 3 + 1] = _trackKLParametersErr[i][1];
					_Errors[_offset + i * 3 + 2] = _trackKLParametersErr[i][2];
				}

				_offset += 6;

				for (Int_t i = 0; i < 4; i++)
				{
					_Param[_offset + i] = _bhabha_mom[i];
					_Errors[_offset + i] = _bhabha_mom_err[i];
				}

				_offset += 4;

				for (Int_t i = 0; i < 3; i++)
				{
					_Param[_offset + i] = _bhabha_vtx[i];
					_Errors[_offset + i] = _bhabhaVtxErr[i];
				}

				_offset += 3;

				if (_offset != _N_free + _N_const)
					throw ErrorHandling::ErrorCodes::DOUBLE_PM_KIN_FIT;
			}
			catch (ErrorHandling::ErrorCodes &err)
			{
				return err;
			}

			if (_chargedKSVtx.size() != 3)
				return ErrorHandling::ErrorCodes::RANGE;
			SetPMDoubleKSVertex(_chargedKSVtx);
			KinFitter::ParameterInitialization(_Param.data(), _Errors.data());

			_CHISQRMIN = KinFitter::FitFunction();

			if (LastFitError() != ErrorHandling::ErrorCodes::NO_ERROR)
				return LastFitError();
			if (!LastFitConverged())
				return ErrorHandling::ErrorCodes::DOUBLE_PM_KIN_FIT;
			KinFitter::GetResults(_X_min, _V_min, _X_init_min, _V_init, _trkKSFit.data(), _KchrecKSFit, _KchboostKSFit, _trkKLFit.data(), _KchrecKLFit, _KchboostKLFit, _ipFit, _phiMomFit);

			_isConverged = 1;
		}
		else
		{
			_isConverged = 0;
		}

		if (_isConverged)
			return ErrorHandling::ErrorCodes::NO_ERROR;
		else
			return ErrorHandling::ErrorCodes::DOUBLE_PM_KIN_FIT;
	}
}