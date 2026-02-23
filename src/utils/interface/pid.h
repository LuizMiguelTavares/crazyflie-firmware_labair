/**
 *    ||          ____  _ __
 * +------+      / __ )(_) /_______________ _____  ___
 * | 0xBC |     / __  / / __/ ___/ ___/ __ `/_  / / _ \
 * +------+    / /_/ / / /_/ /__/ /  / /_/ / / /_/  __/
 *  ||  ||    /_____/_/\__/\___/_/   \__,_/ /___/\___/
 *
 * Crazyflie control firmware
 *
 * Copyright (C) 2011-2012 Bitcraze AB
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, in version 3.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program. If not, see <http://www.gnu.org/licenses/>.
 *
 *
 * pid.h - implementation of the PID regulator
 */
#ifndef PID_H_
#define PID_H_

#include <stdbool.h>
#include "filter.h"
#include "stabilizer_types.h"

#define DEFAULT_PID_INTEGRATION_LIMIT 5000.0
#define DEFAULT_PID_OUTPUT_LIMIT      0.0

typedef struct
{
  float k_smc;
  float lambda_smc;
  float sigma_smc;
  float outSMC;
  int axis;
  float outPID;
  float s_smc;
  float ki_smc;
  float delta_smc;
  float kj_smc;
  float sigma_sdelta_smc;
  float k_min_smc;
  float k_max_smc;
  float integ_st_smc;
  float i_st_limit_smc;
  float alpha0_smc;
  float alpha1_smc;
  float h0_smc;
  float h1_smc;
} SMC;

typedef struct
{
  float desired;      //< set point
  float error;        //< error
  float prevMeasured; //< previous measurement
  float integ;        //< integral
  float deriv;        //< derivative
  float kp;           //< proportional gain
  float ki;           //< integral gain
  float kd;           //< derivative gain
  float kff;          //< feedforward gain
  float outP;         //< proportional output (debugging)
  float outI;         //< integral output (debugging)
  float outD;         //< derivative output (debugging)
  float outFF;        //< feedforward output (debugging)
  float iLimit;       //< integral limit, absolute value. '0' means no limit.
  float outputLimit;  //< total PID output limit, absolute value. '0' means no limit.
  float dt;           //< delta-time dt
  lpf2pData dFilter;  //< filter for D term
  bool enableDFilter; //< filter for D term enable flag
  SMC smc;
} PidObject;

/**
 * PID object initialization.
 *
 * @param[out] pid   A pointer to the pid object to initialize.
 * @param[in] desired  The initial set point.
 * @param[in] kp        The proportional gain
 * @param[in] ki        The integral gain
 * @param[in] kd        The derivative gain
 * @param[in] kff       The feedforward gain
 * @param[in] dt        Delta time since the last call
 * @param[in] samplingRate Frequency the update will be called
 * @param[in] cutoffFreq   Frequency to set the low pass filter cutoff at
 * @param[in] enableDFilter Enable setting for the D lowpass filter
 */
 void pidInit(PidObject* pid, const float desired, const float kp,
              const float ki, const float kd, const float kff, const float dt,
              const float samplingRate, const float cutoffFreq,
              bool enableDFilter);

/**
 * PID object initialization.
 *
 * @param[out] pid   A pointer to the pid object to initialize.
 * @param[in] k_smc Uncertainty magnitude gain
 * @param[in] lambda_smc  Sliding surface gain
 * @param[in] sigma_smc   Boundary layer size
 * @param[in] ki_smc   Adaptive SMC gain
 * @param[in] delta_smc   Adaptive SMC gain
 * @param[in] kj_smc   Adaptive SMC gain
 * @param[in] sigma_sdelta_smc   Boundary layer size
 */
void smcInit(PidObject* pid, const float k_smc, const float lambda_smc,
             const float sigma_smc, const float ki_smc, const float delta_smc, const float kj_smc, const float sigma_sdelta_smc, const int axis_smc);

/**
 * Set the integral limit for this PID in deg.
 *
 * @param[in] pid   A pointer to the pid object.
 * @param[in] limit Pid integral swing limit.
 */
void pidSetIntegralLimit(PidObject* pid, const float limit);

/**
 * Reset the PID error values
 *
 * @param[in] pid    A pointer to the pid object.
 * @param[in] initial Initial value of the controlled state.
 */
void pidReset(PidObject* pid, float initial);

/**
 * Update the PID parameters.
 *
 * @param[in] pid         A pointer to the pid object.
 * @param[in] measured    The measured value
 * @param[in] isYawAngle  Set to TRUE if it is a PID on yaw angle, set to false otherwise
 * @return PID algorithm output
 */
float pidUpdate(PidObject* pid, const float measured, const bool isYawAngle);

/**
 * Update the PID parameters with sliding mode control.
 *
 * @param[in] pid         A pointer to the pid object.
 * @param[in] measured    The measured value
 * @param[in] isYawAngle  Set to TRUE if it is a PID on yaw angle, set to false otherwise
 * @return PID algorithm output
 */
float pidUpdateSMC(PidObject* pid, const float measured, const bool isYawAngle, const setpoint_t *setpoint, const state_t *state);


/**
 * Set a new set point for the PID to track.
 *
 * @param[in] pid   A pointer to the pid object.
 * @param[in] desired The new set point
 */
void pidSetDesired(PidObject* pid, const float desired);

/**
 * Set a new set point for the PID to track.
 * @return The set point
 */
float pidGetDesired(PidObject* pid);

/**
 * Find out if PID is active
 * @return TRUE if active, FALSE otherwise
 */
bool pidIsActive(PidObject* pid);

/**
 * Set a new proportional gain for the PID.
 *
 * @param[in] pid   A pointer to the pid object.
 * @param[in] kp    The new proportional gain
 */
void pidSetKp(PidObject* pid, const float kp);

/**
 * Set a new integral gain for the PID.
 *
 * @param[in] pid   A pointer to the pid object.
 * @param[in] ki    The new integral gain
 */
void pidSetKi(PidObject* pid, const float ki);

/**
 * Set a new derivative gain for the PID.
 *
 * @param[in] pid   A pointer to the pid object.
 * @param[in] kd    The derivative gain
 */
void pidSetKd(PidObject* pid, const float kd);

/**
 * Set a new feed-froward gain for the PID.
 *
 * @param[in] pid   A pointer to the pid object.
 * @param[in] kff    The new proportional gain
 */
void pidSetKff(PidObject* pid, const float kff);

/**
 * Set a new dt gain for the PID. Defaults to IMU_UPDATE_DT upon construction
 *
 * @param[in] pid   A pointer to the pid object.
 * @param[in] dt    Delta time
 */
void pidSetDt(PidObject* pid, const float dt);

/**
 * Reset the Dfilter and set cutoff frequency
 *
 * @param[out] pid   A pointer to the pid object to initialize.
 * @param[in] samplingRate Frequency the update will be called
 * @param[in] cutoffFreq   Frequency to set the low pass filter cutoff at
 * @param[in] enableDFilter Enable setting for the D lowpass filter
*/
void filterReset(PidObject* pid, const float samplingRate, const float cutoffFreq, bool enableDFilter);

#endif /* PID_H_ */
