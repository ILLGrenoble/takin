/**
 * S(Q, E) python interface
 * @author Tobias Weber <tobias.weber@tum.de>
 * @date aug-2015
 * @license GPLv2
 *
 * ----------------------------------------------------------------------------
 * Takin (inelastic neutron scattering software package)
 * Copyright (C) 2017-2024  Tobias WEBER (Institut Laue-Langevin (ILL),
 *                          Grenoble, France).
 * Copyright (C) 2013-2017  Tobias WEBER (Technische Universitaet Muenchen
 *                          (TUM), Garching, Germany).
 *
 * This program is free software; you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation; version 2 of the License.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along
 * with this program; if not, write to the Free Software Foundation, Inc.,
 * 51 Franklin Street, Fifth Floor, Boston, MA 02110-1301 USA.
 * ----------------------------------------------------------------------------
 */

#include "sqw_py.h"
#include "tlibs/string/string.h"
#include "tlibs/log/log.h"
#include "tlibs/file/file.h"

#include <boost/dll/runtime_symbol_info.hpp>
#include <boost/python/stl_iterator.hpp>

using t_real = t_real_reso;


static const char* pcModIdent = "py";
static const char* pcModName = "Python Scripting";
static const char* pcModHelp = R"RAWSTR(Python Scripting Module.

This module allows for the inclusion of user-provided S(Q, E) Python scripts for use with the convolution simulator or fitter.

Please refer to the Takin help for more information and tutorials.)RAWSTR";


#define MAX_PARAM_VAL_SIZE 128


SqwPy::SqwPy(const std::string& strFile) : m_pmtx(std::make_shared<std::mutex>())
{
	if(!tl::file_exists(strFile.c_str()))
	{
		tl::log_err("Could not find Python script file: \"", strFile, "\".");
		m_bOk = false;
		return;
	}

	std::string strDir = tl::get_dir(strFile);
	std::string strMod = tl::get_file_noext(tl::get_file_nodir(strFile));
	const bool bSetScriptCWD = true;

	try	// mandatory stuff
	{
		static bool bInited = false;
		if(!bInited)
		{
			::Py_InitializeEx(0);
			if(!::Py_IsInitialized())
			{
				tl::log_err("Cannot initialise Python interpreter.");
				return;
			}

			std::string strPy = Py_GetVersion();
			tl::find_all_and_replace(strPy, std::string("\n"), std::string(", "));
			tl::log_debug("Initialised Python interpreter version ", strPy, ".");
			bInited = true;
		}

		// set script paths
		m_sys = py::import("sys");
		py::dict sysdict = py::extract<py::dict>(m_sys.attr("__dict__"));
		py::list path = py::extract<py::list>(sysdict["path"]);
		path.append(strDir.c_str());
		path.append(".");
		std::string strSitePackages = // one directory above the takinmod_py binary
			(boost::dll::program_location().parent_path().parent_path() 
				/ "site-packages").string();
		path.append(strSitePackages.c_str());
		tl::log_debug("Using site-packages path: ", strSitePackages);

		if(bSetScriptCWD)
		{
			// set script working directory -> warning: also sets main cwd
			m_os = py::import("os");
			py::dict osdict = py::extract<py::dict>(m_os.attr("__dict__"));
			py::object pycwd = osdict["chdir"];
			if(!!pycwd)
				pycwd(strDir.c_str());
			else
				tl::log_warn("Cannot set python script working directory.");
		}

		// import takin functions
		m_mod = py::import(strMod.c_str());
		if(m_mod.is_none())
		{
			tl::log_err("Invalid Python module \"", strMod, "\".");
			m_bOk = false;
			return;
		}

		py::dict moddict = py::extract<py::dict>(m_mod.attr("__dict__"));
		m_Sqw = moddict["TakinSqw"];
		m_bOk = !!m_Sqw;
		if(!m_bOk)
			tl::log_err("Python script has no TakinSqw function.");

		try	// optional stuff
		{
			if(moddict.has_key("TakinInit"))
			{
				m_Init = moddict["TakinInit"];
				if(!!m_Init)
					m_Init();
			}
			else
			{
				tl::log_warn("Python script has no TakinInit function.");
			}

			if(moddict.has_key("TakinLattice"))
				m_Lattice = moddict["TakinLattice"];
			else
				tl::log_warn("Python script has no TakinLattice function.");

			if(moddict.has_key("TakinDisp"))
				m_Disp = moddict["TakinDisp"];
			else
				tl::log_warn("Python script has no TakinDisp function.");

			if(moddict.has_key("TakinBackground"))
				m_Background = moddict["TakinBackground"];
			else
				tl::log_warn("Python script has no TakinBackground function.");
		}
		catch(const py::error_already_set& ex) {}
	}
	catch(const py::error_already_set& ex)
	{
		PyErr_Print();
		PyErr_Clear();

		m_bOk = false;
	}
}

SqwPy::~SqwPy()
{
	//tl::log_debug("Unloading Python interpreter.");
	//Py_FinalizeEx();
}


/**
 * dispersion relation, E(Q)
 */
std::tuple<std::vector<t_real>, std::vector<t_real>>
	SqwPy::disp(t_real dh, t_real dk, t_real dl) const
{
	if(!m_bOk)
	{
		tl::log_err("Interpreter has not initialised, cannot query S(Q, E).");
		return std::make_tuple(std::vector<t_real>(), std::vector<t_real>());
	}


	std::lock_guard<std::mutex> lock(*m_pmtx);

	std::vector<t_real> vecEs, vecWs;

	try
	{
		if(!!m_Disp)
		{
			py::object lst = m_Disp(dh, dk, dl);
			py::stl_input_iterator<py::object> iterLst(lst);
			py::stl_input_iterator<py::object> endLst;

			if(iterLst != endLst)
			{
				py::object _vecE = *iterLst;
				py::stl_input_iterator<t_real> iterE(_vecE);
				py::stl_input_iterator<t_real> endE;

				while(iterE != endE)
					vecEs.push_back(*iterE++);
			}

			if(++iterLst != endLst)
			{
				py::object _vecW = *iterLst;
				py::stl_input_iterator<t_real> iterW(_vecW);
				py::stl_input_iterator<t_real> endW;

				while(iterW != endW)
					vecWs.push_back(*iterW++);
			}
		}
	}
	catch(const py::error_already_set& ex)
	{
		PyErr_Print();
		PyErr_Clear();
	}

	return std::make_tuple(vecEs, vecWs);
}


/**
 * S(Q,E), queried for every mc point
 */
t_real SqwPy::operator()(t_real dh, t_real dk, t_real dl, t_real dE) const
{
	if(!m_bOk)
	{
		tl::log_err("Interpreter has not initialised, cannot query S(Q, E).");
		return t_real(0);
	}


	std::lock_guard<std::mutex> lock(*m_pmtx);
	try
	{
		return py::extract<t_real>(m_Sqw(dh, dk, dl, dE));
	}
	catch(const py::error_already_set& ex)
	{
		PyErr_Print();
		PyErr_Clear();
	}

	return 0.;
}


/**
 * background function, only queried for every mc point
 */
t_real SqwPy::GetBackground(t_real dh, t_real dk, t_real dl, t_real dE) const
{
	if(!m_bOk)
	{
		tl::log_err("Interpreter has not initialised, cannot query background.");
		return t_real(0);
	}

	std::lock_guard<std::mutex> lock(*m_pmtx);
	try
	{
		if(!!m_Background)
			return py::extract<t_real>(m_Background(dh, dk, dl, dE));
	}
	catch(const py::error_already_set& ex)
	{
		PyErr_Print();
		PyErr_Clear();
	}

	return 0.;
}


/**
 * Gets model variables.
 */
std::vector<SqwBase::t_var> SqwPy::GetVars() const
{
	std::vector<SqwBase::t_var> vecVars;
	if(!m_bOk)
	{
		tl::log_err("Interpreter has not initialised, cannot get variables.");
		return vecVars;
	}

	try
	{
		py::dict dict = py::extract<py::dict>(m_mod.attr("__dict__"));

		for(py::ssize_t i = 0; i < py::len(dict.items()); ++i)
		{
			// name
			std::string strName = py::extract<std::string>(dict.items()[i][0]);
			if(strName.length() == 0) continue;
			if(strName[0] == '_') continue;

			// filter out non-prefixed variables
			if(m_strVarPrefix.size() && strName.substr(0,m_strVarPrefix.size()) != m_strVarPrefix)
				continue;

			// type
			std::string strType = py::extract<std::string>(dict.items()[i][1]
				.attr("__class__").attr("__name__"));
			if(strType=="module" || strType=="NoneType" || strType=="type")
				continue;
			if(strType.find("func") != std::string::npos)
				continue;

			// value
			std::string strValue = py::extract<std::string>(dict.items()[i][1].attr("__repr__")());
			if(strValue.length() > MAX_PARAM_VAL_SIZE)
			{
				//tl::log_warn("Value of variable \"", strName, "\" is too large, skipping.");
				continue;
			}

			SqwBase::t_var var;
			std::get<0>(var) = std::move(strName);
			std::get<1>(var) = std::move(strType);
			std::get<2>(var) = std::move(strValue);

			vecVars.push_back(var);
		}
	}
	catch(const py::error_already_set& ex)
	{
		PyErr_Print();
		PyErr_Clear();
	}

	return vecVars;
}


/**
 * Sets model variables.
 */
void SqwPy::SetVars(const std::vector<SqwBase::t_var>& vecVars)
{
	if(!m_bOk)
	{
		tl::log_err("Interpreter has not initialised, cannot set variables.");
		return;
	}

	try
	{
		py::dict dict = py::extract<py::dict>(m_mod.attr("__dict__"));
		std::vector<bool> vecVarsSet;
		for(std::size_t iCurVar = 0; iCurVar < vecVars.size(); ++iCurVar)
			vecVarsSet.push_back(false);

		for(py::ssize_t i = 0; i < py::len(dict.items()); ++i)
		{
			// variable name
			std::string strName = py::extract<std::string>(dict.items()[i][0]);
			if(strName.length() == 0) continue;
			if(strName[0] == '_') continue;

			// look for the variable name in vecVars
			bool bFound = false;
			std::string strNewVal;
			for(std::size_t iCurVar=0; iCurVar<vecVars.size(); ++iCurVar)
			{
				const SqwBase::t_var& var = vecVars[iCurVar];
				if(std::get<0>(var) == strName)
				{
					bFound = true;
					strNewVal = std::get<2>(var);
					vecVarsSet[iCurVar] = true;
					break;
				}
			}
			if(!bFound)
				continue;

			// cast new value to variable type
			dict[strName] = py::eval(py::str(strNewVal), dict);
		}

		for(std::size_t iCurVar = 0; iCurVar < vecVarsSet.size(); ++iCurVar)
		{
			bool bVarSet = vecVarsSet[iCurVar];
			if(!bVarSet)
			{
				tl::log_err("Could not set variable \"", std::get<0>(vecVars[iCurVar]),
					"\" as it was not found.");
			}
		}

		// TODO: check for changed parameters and if reinit is needed
		if(!!m_Init)
		{
			m_Init();
		}
	}
	catch(const py::error_already_set& ex)
	{
		PyErr_Print();
		PyErr_Clear();
	}
}


/**
 * inform script about the crystal lattice
 */
void SqwPy::SetLattice(t_real a, t_real b, t_real c,
	t_real alpha, t_real beta, t_real gamma,
	t_real orient1_x, t_real orient1_y, t_real orient1_z,
	t_real orient2_x, t_real orient2_y, t_real orient2_z)
{
	if(!m_bOk)
	{
		tl::log_err("Interpreter has not initialised, cannot set crystal infos.");
		return;
	}

	std::lock_guard<std::mutex> lock(*m_pmtx);
	try
	{
		if(!m_Lattice)
			return;
		m_Lattice(a, b, c, alpha, beta, gamma,
			orient1_x, orient1_y, orient1_z,
			orient2_x, orient2_y, orient2_z);
	}
	catch(const py::error_already_set& ex)
	{
		PyErr_Print();
		PyErr_Clear();
	}
}


SqwBase* SqwPy::shallow_copy() const
{
	SqwPy* pSqw = new SqwPy();
	*static_cast<SqwBase*>(pSqw) = *static_cast<const SqwBase*>(this);

	pSqw->m_pmtx = this->m_pmtx;
	pSqw->m_sys = this->m_sys;
	pSqw->m_os = this->m_os;
	pSqw->m_mod = this->m_mod;
	pSqw->m_Sqw = this->m_Sqw;
	pSqw->m_Init = this->m_Init;
	pSqw->m_Lattice = this->m_Lattice;
	pSqw->m_Disp = this->m_Disp;
	pSqw->m_Background = this->m_Background;

	return pSqw;
}




// ----------------------------------------------------------------------------
// SO interface
#ifdef BUILD_PLUGIN

#include <boost/dll/alias.hpp>
#include "../sqw_proc.h"
#include "../sqw_proc_impl.h"
#include "libs/version.h"


std::tuple<std::string, std::string, std::string, std::string> sqw_info()
{
	//tl::log_info("In ", __func__, ".");
	return std::make_tuple(TAKIN_VER, pcModIdent, pcModName, pcModHelp);
}


std::shared_ptr<SqwBase> sqw_construct(const std::string& strCfgFile)
{
	//tl::log_info("In ", __func__, ".");
	//return std::make_shared<SqwPy>(strCfgFile);
	return std::make_shared<SqwProc<SqwPy>>(strCfgFile);
}


SqwBase* sqw_construct_raw(const std::string& strCfgFile)
{
	return new SqwProc<SqwPy>(strCfgFile);
}


void sqw_destruct_raw(SqwBase* sqw)
{
	if(sqw) delete sqw;
}


// exports from so file
BOOST_DLL_ALIAS(sqw_info, takin_sqw_info);

// construction interface
BOOST_DLL_ALIAS(sqw_construct, takin_sqw);

// alternate raw construction interface
//BOOST_DLL_ALIAS(sqw_construct_raw, takin_sqw_new);
//BOOST_DLL_ALIAS(sqw_destruct_raw, takin_sqw_del);

#endif
// ----------------------------------------------------------------------------



// ----------------------------------------------------------------------------
// external program
#ifdef BUILD_APPLI

#include "../sqw_proc.h"
#include "../sqw_proc_impl.h"
#include "libs/version.h"


int main(int argc, char** argv)
{
	if(argc <= 2)
	{
		std::cout << "#\n# This is a Takin plugin module.\n#\n";
		std::cout << "module_ident: " << pcModIdent << "\n";
		std::cout << "module_name: " << pcModName << "\n";
		std::cout << "module_type: sqw\n";
		std::cout << "required_takin_version: " << TAKIN_VER << "\n";
		std::cout << "module_help: begin\n" << pcModHelp << "\nmodule_help: end\n";
		std::cout.flush();
		return 0;
	}

	const char* pcCfgFile = argv[1];
	const char* pcSharedMem = argv[2];
	SqwProc<SqwPy> proc(pcCfgFile, SqwProcStartMode::START_CHILD, pcSharedMem);

	return 0;
}


#endif
// ----------------------------------------------------------------------------
