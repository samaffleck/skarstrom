### Added — pressure setpoint on a pump stream
- A Pump stream can hold the bed-end pressure at a setpoint, as a PID control
  valve in front of a pilot-plant vacuum pump does. Turn it on with
  `endpoint[N].use_setpoint`. The setpoint is a pressure profile (`pressure`
  or `pressure_<kind>_<field>`, as on a valve stream). The pump's flow (power,
  speed and ultimate pressure) is scaled by a smooth proportional valve over
  `endpoint[N].proportional_band` (default 1 % of the setpoint, at least
  100 Pa), so a pump that cannot keep up runs at its full flow and the bed
  stays above the setpoint. The logged power is scaled with the flow.
  Builder: `build::SetPumpSetpoint(data, endpoint, profile)` (`"none"` turns
  it off). Python: `sk.PumpStream(..., setpoint=..., proportional_band=...)`.
  The deck format version 2 writes the setpoint as the stream's `pressure`.
  `PumpBoundaryStream` is at class version 4; older decks load with the
  setpoint off.
