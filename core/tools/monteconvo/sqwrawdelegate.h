/**
 * interface for S(Q, E) models
 * @author Tobias Weber <tobias.weber@tum.de>
 * @date 6-apr-2020
 * @license GPLv2
 *
 * ----------------------------------------------------------------------------
 * Takin (inelastic neutron scattering software package)
 * Copyright (C) 2017-2023  Tobias WEBER (Institut Laue-Langevin (ILL),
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

#ifndef __MCONV_SQW_RAWDELEGATE_H__
#define __MCONV_SQW_RAWDELEGATE_H__

#include "sqwbase.h"


class SqwRawDelegate : public SqwBase
{
public:
	SqwRawDelegate() = delete;

	SqwRawDelegate(SqwBase* pDelegate) : m_pDelegate{pDelegate}
	{
	}

	virtual ~SqwRawDelegate()
	{
	}

	virtual std::tuple<std::vector<t_real_reso>, std::vector<t_real_reso>>
		disp(t_real_reso dh, t_real_reso dk, t_real_reso dl) const override
	{
		return m_pDelegate->disp(dh, dk, dl);
	}

	virtual t_real_reso operator()(t_real_reso dh, t_real_reso dk, t_real_reso dl, t_real_reso dE) const override
	{
		return m_pDelegate->operator()(dh, dk, dl, dE);
	}

	virtual t_real_reso GetBackground(
		t_real_reso dh, t_real_reso dk, t_real_reso dl, t_real_reso dE) const override
	{
		return m_pDelegate->GetBackground(dh, dk, dl, dE);
	}

	virtual bool IsOk() const override
	{
		return m_pDelegate->IsOk();
	}


	virtual std::vector<t_var> GetVars() const override
	{
		return m_pDelegate->GetVars();
	}

	virtual const std::vector<t_var_fit>& GetFitVars() const override
	{
		return m_pDelegate->GetFitVars();
	}

	virtual void SetVars(const std::vector<t_var>& vars) override
	{
		m_pDelegate->SetVars(vars);
	}

	virtual bool SetErrIfAvail(const std::string& strKey, const std::string& strNewErr) override
	{
		return m_pDelegate->SetErrIfAvail(strKey, strNewErr);
	}

	virtual bool SetRangeIfAvail(const std::string& strKey, const std::string& strNewRange) override
	{
		return m_pDelegate->SetRangeIfAvail(strKey, strNewRange);
	}

	virtual void InitFitVars(const std::vector<t_var_fit>& vecFit) override
	{
		m_pDelegate->InitFitVars(vecFit);
	}

	virtual bool SetVarIfAvail(const std::string& strKey, const std::string& strNewVal) override
	{
		return m_pDelegate->SetVarIfAvail(strKey, strNewVal);
	}


	virtual void SetLattice(t_real_reso a, t_real_reso b, t_real_reso c,
		t_real_reso alpha, t_real_reso beta, t_real_reso gamma,
		t_real_reso orient1_x, t_real_reso orient1_y, t_real_reso orient1_z,
		t_real_reso orient2_x, t_real_reso orient2_y, t_real_reso orient2_z) override
	{
		m_pDelegate->SetLattice(a, b, c, alpha, beta, gamma,
			orient1_x, orient1_y, orient1_z, orient2_x, orient2_y, orient2_z);
	}


	virtual const SqwBase& operator=(const SqwBase& sqw) override
	{
		return m_pDelegate->operator=(sqw);
	}


	virtual SqwBase* shallow_copy() const override
	{
		SqwRawDelegate *pDelegate = new SqwRawDelegate(m_pDelegate->shallow_copy());
		return pDelegate;
	}


private:
	SqwBase* m_pDelegate = nullptr;
};


#endif

