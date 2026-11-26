/*
 * Copyright Université Rennes and Université Bretagne Sud
 * contributor(s) : Bertrand Le Gal,
 *                  Abdallah Abdallah,
 *                  Camille  Monière (2025-2026)
 *
 * bertrand.le-gal@univ-rennes.fr,
 * abdallah.abdallah@univ-ubs.fr,
 * camille.moniere@univ-ubs.fr
 *
 * This software is governed by the CeCILL license under French law and
 * abiding by the rules of distribution of free software.  You can  use,
 * modify and/ or redistribute the software under the terms of the CeCILL
 * license as circulated by CEA, CNRS and INRIA at the following URL
 * "http://www.cecill.info".
 *
 * As a counterpart to the access to the source code and  rights to copy,
 * modify and redistribute granted by the license, users are provided only
 * with a limited warranty  and the software's author,  the holder of the
 * economic rights,  and the successive licensors  have only  limited
 * liability.
 *
 * In this respect, the user's attention is drawn to the risks associated
 * with loading,  using,  modifying and/or developing or reproducing the
 * software by the user in light of its specific status of free software,
 * that may mean  that it is complicated to manipulate,  and  that  also
 * therefore means  that it is reserved for developers  and  experienced
 * professionals having in-depth computer knowledge. Users are therefore
 * encouraged to load and test the software's suitability as regards their
 * requirements in conditions enabling the security of their systems and/or
 * data to be ensured and,  more generally, to use and operate it in the
 * same conditions as regards security.
 *
 * The fact that you are presently reading this means that you have had
 * knowledge of the CeCILL license and that you accept its terms.
 */
#pragma once
#include <cmath>
#include <cstdio>
//
//
//
static bool first_allocation = false;
//
//
//
class metrics
{
  public:
	metrics(const float f1, const float f2, const float f3)
		: alpha(f1), beta(f2), gamma(f3)
	{
	}

	virtual float first_penalty(const float p_max1, const float p_maxSf) = 0;

	virtual float frozen_penalty(const float p_max1, const float p_maxSf) = 0;

	virtual float symbol_penalty(const float p_max1, const float p_maxSi) = 0;

	virtual bool is_ascending_order() = 0;

	virtual ~metrics()
	{
	}

  protected:
	const float alpha;
	const float beta;
	const float gamma;
};
//
//
//
class metrics_1 : public metrics
{
  public:
	metrics_1()
		: metrics(1.0f, 0.0f, 1.0f)
	{
		if (first_allocation == true)
			printf("(DD) Allocating metrics_1 (%f, %f, %f)...\n", alpha, beta, gamma);
		first_allocation = false;
	}

	float first_penalty(const float, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return alpha * std::log(sat_p_maxSi);
	}

	float frozen_penalty(const float, const float p_maxSf) override
	{
		const float sat_p_maxSf = std::max(p_maxSf, 1e-31f);
		return beta * std::log(sat_p_maxSf);
	}

	float symbol_penalty(const float, const float p_maxSi) override
	{
		const float sat_p_maxSf = std::max(p_maxSi, 1e-31f);
		return gamma * std::log(sat_p_maxSf);
	}

	bool is_ascending_order() override
	{
		return true;
	}
};
//
//
//
class metrics_2 : public metrics
{
  public:
	metrics_2()
		: metrics(0.2f, 0.2f, 0.5f)
	{
		if (first_allocation == true)
			printf("(DD) Allocating metrics_2 (%f, %f, %f)...\n", alpha, beta, gamma);
		first_allocation = false;
	}

	float first_penalty(const float, const float p_Si) override
	{
		const float sat_p_Si = std::max(p_Si, 1e-31f);
		const float resultat = alpha * std::log10(sat_p_Si);
		return resultat;
	}

	float frozen_penalty(const float, const float p_Sf) override
	{
		const float sat_p_Sf = std::max(p_Sf, 1e-31f);
		return beta * std::log10(sat_p_Sf);
	}

	float symbol_penalty(const float, const float p_Si) override
	{
		const float sat_p_Si = std::max(p_Si, 1e-31f);
		return gamma * std::log10(sat_p_Si);
	}

	bool is_ascending_order() override
	{
		return true;
	}
};
//
//
//
class metrics_3 : public metrics
{
  public:
	metrics_3()
		: metrics(1.0f, 0.0f, 1.0f)
	{
		if (first_allocation == true)
			printf("(DD) Allocating metrics_3 (%f, %f, %f)...\n", alpha, beta, gamma);
		first_allocation = false;
	}

	float first_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return alpha * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	float frozen_penalty(const float p_max1, const float p_maxSf) override
	{
		const float sat_p_maxSf = std::max(p_maxSf, 1e-31f);
		return beta * (std::log(sat_p_maxSf) - std::log(p_max1));
	}

	float symbol_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return gamma * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	bool is_ascending_order() override
	{
		return true;
	}
};
//
//
//
class metrics_4 : public metrics
{
  public:
	metrics_4()
		: metrics(0.5f, 0.2f, 0.5f)
	{
		if (first_allocation == true)
			printf("(DD) Allocating metrics_4 (%f, %f, %f)...\n", alpha, beta, gamma);
		first_allocation = false;
	}

	float first_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-6f);
		return alpha * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	float frozen_penalty(const float p_max1, const float p_maxSf) override
	{
		const float sat_p_maxSf = std::max(p_maxSf, 1e-6f);
		return beta * (std::log(sat_p_maxSf) - std::log(p_max1));
	}

	float symbol_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-6f);
		return gamma * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	bool is_ascending_order() override
	{
		return true;
	}
};
//
//
//
class metrics_5 : public metrics
{
  public:
	metrics_5()
		: metrics(0.5f, 0.35f, 0.5f)
	{
		if (first_allocation == true)
			printf("(DD) Allocating metrics_4 (%f, %f, %f)...\n", alpha, beta, gamma);
		first_allocation = false;
	}

	float first_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return alpha * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	float frozen_penalty(const float p_max1, const float p_maxSf) override
	{
		const float sat_p_maxSf = std::max(p_maxSf, 1e-31f);
		return beta * (std::log(sat_p_maxSf) - std::log(p_max1));
	}

	float symbol_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return gamma * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	bool is_ascending_order() override
	{
		return true;
	}
};
//
//
//
class metrics_6 : public metrics
{
  public:
	metrics_6()
		: metrics(0.6f, 0.4f, 0.6f)
	{
		if (first_allocation == true)
			printf("(DD) Allocating metrics_4 (%f, %f, %f)...\n", alpha, beta, gamma);
		first_allocation = false;
	}

	float first_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return alpha * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	float frozen_penalty(const float p_max1, const float p_maxSf) override
	{
		const float sat_p_maxSf = std::max(p_maxSf, 1e-31f);
		return beta * (std::log(sat_p_maxSf) - std::log(p_max1));
	}

	float symbol_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return gamma * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	bool is_ascending_order() override
	{
		return true;
	}
};
//
//
//
class metrics_7 : public metrics
{
  public:
	metrics_7()
		: metrics(0.7f, 0.45f, 0.7f)
	{
		if (first_allocation == true)
			printf("(DD) Allocating metrics_7 (%f, %f, %f)...\n", alpha, beta, gamma);
		first_allocation = false;
	}

	float first_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return alpha * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	float frozen_penalty(const float p_max1, const float p_maxSf) override
	{
		const float sat_p_maxSf = std::max(p_maxSf, 1e-31f);
		return beta * (std::log(sat_p_maxSf) - std::log(p_max1));
	}

	float symbol_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return gamma * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	bool is_ascending_order() override
	{
		return true;
	}
};
//
//
//
class metrics_8 : public metrics
{
  public:
	metrics_8()
		: metrics(0.5f, 0.2f, 0.5f)
	{
		if (first_allocation == true)
			printf("(DD) Allocating metrics_8 (%f, %f, %f)...\n", alpha, beta, gamma);
		first_allocation = false;
	}

	float first_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return alpha * std::log(sat_p_maxSi);
	}

	float frozen_penalty(const float p_max1, const float p_maxSf) override
	{
		const float sat_p_maxSf = std::max(p_maxSf, 1e-31f);
		return beta * (std::log(sat_p_maxSf) - std::log(p_max1));
	}

	float symbol_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return gamma * std::log(sat_p_maxSi);
	}

	bool is_ascending_order() override
	{
		return true;
	}
};
//
//
//
class metrics_9 : public metrics
{
  public:
	metrics_9()
		: metrics(0.5f, 0.2f, 0.5f)
	{
		if (first_allocation == true)
			printf("(DD) Allocating metrics_9 (%f, %f, %f)...\n", alpha, beta, gamma);
		first_allocation = false;
	}

	float first_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return alpha * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	float frozen_penalty(const float p_max1, const float p_maxSf) override
	{
		const float sat_p_maxSf = std::max(p_maxSf, 1e-31f);
		return beta * (std::log(sat_p_maxSf) - std::log(p_max1));
	}

	float symbol_penalty(const float p_max1, const float p_maxSi) override
	{
		const float sat_p_maxSi = std::max(p_maxSi, 1e-31f);
		return gamma * (std::log(sat_p_maxSi) - std::log(p_max1));
	}

	bool is_ascending_order() override
	{
		return true;
	}
};
//
//
//
inline metrics* allocate_metrics(const int metric_ic) {
	metrics* penalties = nullptr;
	     if (metric_ic == 1) penalties = new metrics_1();
	else if (metric_ic == 2) penalties = new metrics_2();
	else if (metric_ic == 3) penalties = new metrics_3();
	else if (metric_ic == 4) penalties = new metrics_4();
	else if (metric_ic == 5) penalties = new metrics_5();
	else if (metric_ic == 6) penalties = new metrics_6();
	else if (metric_ic == 7) penalties = new metrics_7();
	else if (metric_ic == 8) penalties = new metrics_8();
	else if (metric_ic == 9) penalties = new metrics_9();
	else {
		printf("(EE) Unknown SCL metric P=%d [%s:%d]\n", metric_ic, __FILE__, __LINE__);
		exit(EXIT_FAILURE);
	}
	return penalties;
}
//
//
//
