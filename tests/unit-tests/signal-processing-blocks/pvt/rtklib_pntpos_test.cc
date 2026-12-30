/*!
 * \file rtklib_pntpos_test.cc
 * \brief Unit tests for the RTKLIB single point positioning with many observations
 *
 * -----------------------------------------------------------------------------
 *
 * GNSS-SDR is a Global Navigation Satellite System software-defined receiver.
 * This file is part of GNSS-SDR.
 *
 * Copyright (C) 2010-2026  (see AUTHORS file for a list of contributors)
 * SPDX-License-Identifier: GPL-3.0-or-later
 *
 * -----------------------------------------------------------------------------
 */

#include "rtklib.h"
#include "rtklib_ephemeris.h"
#include "rtklib_pntpos.h"
#include "rtklib_rtkcmn.h"
#include "rtklib_rtkpos.h"
#include "rtklib_rtksvr.h"
#include <gtest/gtest.h>
#include <cmath>
#include <vector>


TEST(RtklibPntposTest, ValsolChiSquareThresholdCoversManyDegreesOfFreedom)
{
    // The chi-square table has 300 entries, the threshold is approximated
    // beyond it. The exact thresholds (alpha=0.001) for 120, 200 and 400
    // degrees of freedom are 173.6, 267.5 and 493.1.
    constexpr int NS = 10;
    constexpr int NX = 8;
    std::vector<double> azel(2 * NS);
    std::vector<int> vsat(NS, 1);
    for (int i = 0; i < NS; i++)
        {
            azel[2 * i] = 2.0 * M_PI * i / NS;
            azel[2 * i + 1] = (i % 2 == 0 ? 0.6 : 1.2);
        }
    prcopt_t opt{};
    opt.elmin = 5.0 * M_PI / 180.0;
    opt.maxgdop = 30.0;

    const int dofs[] = {120, 200, 400};
    const double thresholds[] = {173.6, 267.5, 493.1};
    for (int k = 0; k < 3; k++)
        {
            SCOPED_TRACE(dofs[k]);
            const int nv = dofs[k] + NX;
            std::vector<double> v(nv, 0.0);
            char msg[128] = {0};

            v[0] = std::sqrt(0.97 * thresholds[k]);
            EXPECT_EQ(valsol(azel.data(), vsat.data(), NS, &opt, v.data(), nv, NX, msg), 1) << msg;
            v[0] = std::sqrt(1.03 * thresholds[k]);
            EXPECT_EQ(valsol(azel.data(), vsat.data(), NS, &opt, v.data(), nv, NX, msg), 0);
        }
}


TEST(RtklibPntposTest, ValsolAcceptsMoreThanMaxobsSatellites)
{
    // More satellites than MAXOBS, as with all constellations tracked at once.
    // The azimuth/elevation scratch array of valsol() used to hold MAXOBS entries.
    constexpr int N = 2 * MAXOBS + 8;
    std::vector<double> azel(2 * N);
    std::vector<int> vsat(N, 1);
    for (int i = 0; i < N; i++)
        {
            azel[2 * i] = 2.0 * M_PI * i / N;
            azel[2 * i + 1] = (i % 2 == 0 ? 0.6 : 1.2);
        }
    prcopt_t opt{};
    opt.elmin = 5.0 * M_PI / 180.0;
    opt.maxgdop = 30.0;
    const std::vector<double> v(N, 0.0);
    char msg[128] = {0};

    EXPECT_EQ(valsol(azel.data(), vsat.data(), N, &opt, v.data(), N, 8, msg), 1) << msg;
}


TEST(RtklibPntposTest, PntposHandlesMoreThanMaxobsObservations)
{
    // Without navigation data no satellite is usable: the call must fail
    // gracefully and must not touch memory beyond its per-observation arrays.
    constexpr int N = 2 * MAXOBS + 8;
    std::vector<obsd_t> obs(N);
    for (int i = 0; i < N; i++)
        {
            obs[i] = obsd_t{};
            obs[i].sat = 1 + (i % 30);
            obs[i].code[0] = CODE_L1C;
            obs[i].P[0] = 22000000.0 + 1000.0 * i;
        }
    nav_t nav{};
    prcopt_t opt{};
    sol_t sol{};
    std::vector<double> azel(2 * N, 0.0);
    char msg[128] = {0};

    EXPECT_EQ(pntpos(obs.data(), N, &nav, &opt, &sol, azel.data(), nullptr, msg), 0);
}


TEST(RtklibPntposTest, RaimFdeRefersExcludedSatelliteToFinalPosition)
{
    // Eight GPS satellites seen from a known position. One pseudorange is
    // 300 km too long, so the solution with every satellite is rejected and
    // RAIM FDE leaves that satellite out.
    const int N = 8;
    const int FAULTY = 2;
    const double az_deg[N] = {10.0, 55.0, 100.0, 145.0, 190.0, 235.0, 280.0, 325.0};
    const double el_deg[N] = {60.0, 20.0, 45.0, 15.0, 70.0, 30.0, 50.0, 25.0};
    const double orbit_radius = 26560000.0;

    const double pos[3] = {41.275 * D2R, 1.987 * D2R, 80.0};
    double rr[3];
    pos2ecef(pos, rr);

    std::vector<obsd_t> obs(N);
    std::vector<double> rs(6 * N, 0.0);
    const std::vector<double> dts(2 * N, 0.0);
    const std::vector<double> vare(N, 0.0);
    const std::vector<int> svh(N, 0);
    nav_t nav = nav_t();
    for (int i = 0; i < N; i++)
        {
            // Line of sight to the satellite, and the range at which it meets
            // the orbit.
            const double az = az_deg[i] * D2R;
            const double el = el_deg[i] * D2R;
            const double enu[3] = {std::sin(az) * std::cos(el), std::cos(az) * std::cos(el), std::sin(el)};
            double e[3];
            enu2ecef(pos, enu, e);
            const double b = dot(rr, e, 3);
            const double range = -b + std::sqrt(b * b - dot(rr, rr, 3) + orbit_radius * orbit_radius);
            for (int k = 0; k < 3; k++)
                {
                    rs[6 * i + k] = rr[k] + range * e[k];
                }
            obs[i].sat = satno(SYS_GPS, i + 1);
            obs[i].code[0] = CODE_L1C;
            obs[i].P[0] = geodist(&rs[6 * i], rr, e);
            nav.lam[obs[i].sat - 1][0] = LAM_CARR[0];
            nav.lam[obs[i].sat - 1][1] = LAM_CARR[1];
        }
    obs[FAULTY].P[0] += 300000.0;

    prcopt_t opt = prcopt_t();
    opt.navsys = SYS_GPS;
    opt.elmin = 5.0 * D2R;
    opt.maxgdop = 30.0;
    opt.ionoopt = IONOOPT_OFF;
    opt.tropopt = TROPOPT_OFF;

    sol_t sol = sol_t();
    std::vector<double> azel(2 * N, 0.0);
    std::vector<int> vsat(N, 0);
    std::vector<int> excl(N, EXCL_NONE);
    std::vector<double> resp(N, 0.0);
    char msg[128] = {0};

    // As in pntpos(): the solution with every satellite comes first. It is
    // rejected, and it is far enough from the receiver to move the faulty
    // satellite in the sky by more than half a degree.
    ASSERT_EQ(estpos(obs.data(), N, rs.data(), dts.data(), vare.data(), svh.data(), &nav, &opt, &sol,
                  azel.data(), vsat.data(), resp.data(), msg, excl.data()),
        0);
    EXPECT_GT(std::abs(azel[2 * FAULTY + 1] - el_deg[FAULTY] * D2R), 0.5 * D2R);

    ASSERT_EQ(raim_fde(obs.data(), N, rs.data(), dts.data(), vare.data(), svh.data(), &nav, &opt, &sol,
                  azel.data(), vsat.data(), resp.data(), msg, excl.data()),
        1)
        << msg;

    EXPECT_EQ(excl[FAULTY], EXCL_RAIM);
    EXPECT_EQ(vsat[FAULTY], 0);
    for (int k = 0; k < 3; k++)
        {
            EXPECT_NEAR(sol.rr[k], rr[k], 1e-3);
        }
    // Every satellite is reported as seen from the accepted position,
    // including the one that RAIM left out.
    for (int i = 0; i < N; i++)
        {
            SCOPED_TRACE(i);
            EXPECT_NEAR(azel[2 * i], az_deg[i] * D2R, 1e-8);
            EXPECT_NEAR(azel[2 * i + 1], el_deg[i] * D2R, 1e-8);
        }
}


TEST(RtklibPntposTest, PppResumesWithoutSinglePointFix)
{
    const gtime_t start = gpst2time(2300, 100000.0);
    double speed = 0.0;
    std::vector<eph_t> eph(32);
    nav_t nav{};
    nav.eph = eph.data();
    nav.n = static_cast<int>(eph.size());
    for (int i = 0; i < nav.n; ++i)
        {
            eph[i].sat = i + 1;
            eph[i].toe = eph[i].toc = start;
            eph[i].toes = 100000.0;
            eph[i].A = 26560000.0;
            eph[i].i0 = 0.94;
            eph[i].M0 = 0.75 * i;
            eph[i].OMG0 = 2.1 * i;
            nav.lam[i][0] = SPEED_OF_LIGHT_M_S / FREQ1;
            nav.lam[i][1] = SPEED_OF_LIGHT_M_S / FREQ2;
        }
    auto observations = [&](double seconds, double clock_m) {
        const double receiver[3] = {RE_WGS84, speed * seconds, 0.0};
        std::vector<obsd_t> obs;
        for (const auto& satellite : eph)
            {
                obsd_t o{};
                o.time = timeadd(start, seconds);
                o.sat = satellite.sat;
                o.rcv = 1;
                double direction[3]{};
                o.P[0] = 22000000.0;
                for (int j = 0; j < 5; ++j)
                    {
                        double rs[3], dt, variance;
                        eph2pos(timeadd(o.time, -o.P[0] / SPEED_OF_LIGHT_M_S), &satellite, rs, &dt, &variance);
                        o.P[0] = geodist(rs, receiver, direction) - SPEED_OF_LIGHT_M_S * dt + clock_m;
                    }
                if (direction[0] < 0.25)
                    {
                        continue;
                    }
                // Derive Doppler from the range change over one millisecond.
                double rs[3], dt, variance;
                const double moved[3] = {RE_WGS84, speed * (seconds + 0.001), 0.0};
                eph2pos(timeadd(o.time, 0.001 - o.P[0] / SPEED_OF_LIGHT_M_S), &satellite, rs, &dt, &variance);
                const double range = geodist(rs, moved, direction) - SPEED_OF_LIGHT_M_S * dt + clock_m;
                o.P[1] = o.P[0];
                o.code[0] = CODE_L1C;
                o.code[1] = CODE_L2C;
                for (int f = 0; f < 2; ++f)
                    {
                        o.L[f] = o.P[f] / nav.lam[o.sat - 1][f] + 100.0;
                        o.D[f] = (o.P[0] - range) / (0.001 * nav.lam[o.sat - 1][f]);
                        o.SNR[f] = 180;
                    }
                obs.push_back(o);
            }
        return obs;
    };

    for (int mode : {PMODE_PPP_STATIC, PMODE_PPP_KINEMA})
        {
            SCOPED_TRACE(mode);
            speed = mode == PMODE_PPP_KINEMA ? 20.0 : 0.0;
            auto first = observations(0.0, 100.0);
            auto next = observations(1.0, 1100.0);
            ASSERT_GE(first.size(), 5U);
            ASSERT_GE(next.size(), 3U);
            prcopt_t opt = PRCOPT_DEFAULT;
            opt.mode = mode;
            opt.ionoopt = IONOOPT_IFLC;
            opt.elmin = 0.2;
            opt.modear = 0;
            rtk_t rtk{};
            rtkinit(&rtk, &opt);
            EXPECT_EQ(rtkpos(&rtk, first.data(), first.size(), &nav), 1);
            EXPECT_EQ(rtk.sol.stat, SOLQ_PPP);
            EXPECT_NEAR(rtk.sol.rr[4], speed, 0.1);
            // Three GPS satellites cannot give an independent SPP position.
            EXPECT_EQ(rtkpos(&rtk, next.data(), 3, &nav), 1);
            EXPECT_EQ(rtk.sol.stat, SOLQ_PPP);
            EXPECT_EQ(rtk.sol.ns, 3);
            EXPECT_NEAR(rtk.sol.dtr[0], 1100.0, 30.0);
            EXPECT_NEAR(rtk.tt, 1.0, 0.001);
            auto late = observations(2.001, 100.0);  // 1.001 s since the previous epoch
            EXPECT_EQ(rtkpos(&rtk, late.data(), 3, &nav), 0);
            EXPECT_EQ(rtk.sol.stat, SOLQ_NONE);
            EXPECT_EQ(rtkpos(&rtk, late.data(), late.size(), &nav), 1);
            EXPECT_EQ(rtk.sol.stat, SOLQ_PPP);

            // Disable measurement updates to inspect the prediction directly.
            const double previous_y = rtk.sol.rr[1];
            auto half_second = observations(2.501, 100.0);
            rtk.opt.niter = 0;
            rtkpos(&rtk, half_second.data(), half_second.size(), &nav);
            EXPECT_NEAR(rtk.x[1], previous_y + speed * 0.5, 0.05);
            EXPECT_EQ(rtk.sol.stat, SOLQ_NONE);
            rtk.opt.niter = 1;
            auto recovery = observations(3.001, 100.0);
            EXPECT_EQ(rtkpos(&rtk, recovery.data(), 3, &nav), 0);
            EXPECT_EQ(rtkpos(&rtk, recovery.data(), recovery.size(), &nav), 1);
            EXPECT_EQ(rtk.sol.stat, SOLQ_PPP);
            rtkfree(&rtk);
        }
}
