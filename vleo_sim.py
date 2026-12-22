import numpy as np
import matplotlib.pyplot as plt
from pymsis import msis
import datetime

#Earth parameters
rt=6371000 #earth radius m
gm=3.986*10**14 #earth gravitational cte m3/s2

#NRLMSISE density model
f107=70
f107a=70
ap=4

#Satellite parameters
h_0=250000 #in meters
orbit_inclination=0 #in degrees
rs_0=rt+h_0
v_0=np.sqrt(gm/rs_0)
a_sat=0.5 #frontal area
cd=2.3 #drag coefficient
m=50 #mass in kg
ts_0=2*np.pi*np.sqrt(rs_0**3/gm) #orbital period in seg
light_fraction=0.6 #percentage of time when light arrives at solar panels

#ABEP and Power Subsystem parameters
a_in=0.23#intake area
v_ex=19800 #exhausting velocity of gases
ionization_energy=1.5*10**7 #Needed energy supplied to intake gases to be ionized [J/kg]
abep_eff=0.8
emax=288000 #Nominal battery capacity in Joules
dod=0.3 #Depth of Discharge
bat_eff=0.95 #Battery discharging and charging efficiency
soc_max=0.8 #State of Charge (initial percentage)
solar_panel=150 #Maximum power in Watts from Sun (in Zenith)
kp=0.00005 #proportional gain for throttle
ki=5e-9
kd=0.001

#Simulation period
dt=10
time_interval=86400*10 #time to evaluate in seconds (cannot be a float)
times=list(range(0,time_interval,dt))
sim_start_date=datetime.datetime(2026,9,21,0,0,0)


def density_nrlmsise(h, lat, lon, current_time_seconds, f107, f107a, ap):
    h_km = h / 1000.0
    if h_km < 0:
        h_km = 0.0

    current_date = sim_start_date + datetime.timedelta(seconds=current_time_seconds)
    aps = [[ap] * 7] #the function requires a aps array with 7 elements

    output = msis.calculate(current_date, lon, lat, [h_km], f107, f107a, aps)
    return np.squeeze(output)[0] #pymsis already returns kg/m3

def ground_point(orbital_angle, incl, t):
    #latitude and longitude below the satellite, in degrees
    inclination = np.radians(incl)  #Orbital inclination
    lat = np.degrees(np.arcsin(np.sin(inclination) * np.sin(orbital_angle)))
    earth_rotation_rate = 7.2921e-5  #Earth rotation rate [rad/s]
    lon_base = np.degrees(np.arctan2(np.cos(inclination) * np.sin(orbital_angle), np.cos(orbital_angle)))
    lon = (lon_base - np.degrees(earth_rotation_rate * t)) % 360
    if lon>180:
        lon-=360
    return lat,lon

def drag (rho, v, cd,a):
    d=0.5*rho*v**2*cd*a
    return d

def abep_thrust(a_in,v_ex,v,dens):
    mf=dens*v*a_in
    t=mf*v_ex
    return t

def battery (engine_power,solar_panel,emax,soc_max,dod,soc,bat_eff,light,dt):
    limit=soc_max-dod
    current_soc=soc
    if light==0: #light 0 corresponds to dark phase (discharge)
        current_soc=soc-(engine_power*dt)/emax
        current_soc=max(current_soc,limit)
    if light==1: #light 1 corresponds to light phase (charge)
        current_soc=soc+bat_eff*(dt*solar_panel)/emax
        current_soc=min(current_soc,soc_max)
    return current_soc

def pid_controller(kp,ki,kd,dt,error,integral_error,previous_error):
    p_term=kp*error

    integral_error=integral_error+(dt*error)
    integral_error=max(min(integral_error,500000),-500000) #anti-windup: the integral error always must be inbounds the margin
    i_term=ki*integral_error

    derivative_error=(error-previous_error)/dt
    d_term=kd*derivative_error

    throttle=1+p_term+i_term+d_term
    throttle=max(0,min(throttle,1.2)) #the engine is limited due to security reasons
    return throttle,integral_error,error

def altitudes (h_0,sim_start_date,incl,f107,f107a,ap,time_interval,dt,cd,a_sat,a_in,v_ex,ionization_energy,abep_eff,light_fraction,solar_panel,emax,soc_max,dod,bat_eff,kp,ki,kd):
    h=h_0

    #earth parameters
    rt=6371000  # earth radius m
    gm=3.986*10**14  # earth gravitational cte m3/s2

    r=rt+h
    v=np.sqrt(gm/r)
    limit=soc_max-dod
    soc=soc_max
    altitudes=[]
    soc_list=[]
    solar=[]
    throttle_list=[]

    previous_error=h_0-h
    integral_error=0

    for i in range (0,time_interval,dt):
        error=h_0-h
        throttle,integral_error,previous_error=pid_controller(kp,ki,kd,dt,error, integral_error, previous_error)
        ts=2*np.pi*np.sqrt(r**3/gm)
        orbital_angle=(2*np.pi/ts)*(i%ts)
        t_light=ts*light_fraction
        time_in_light=i%ts
        if time_in_light<=t_light:
            light=1
        else:
            light=0

        lat,lon=ground_point(orbital_angle,incl,i)
        dens=density_nrlmsise(h,lat,lon,i,f107,f107a,ap)
        d=drag(dens,v,cd,a_sat)

        #Different scenarios
        if a_in==0 or v_ex==0: #NO ABEP
            t=0
            engine_power=0
            light=0
            solar_power=0
        else: #ABEP with Duty Cycle
            m_in=dens*v*a_in
            power_kinetic=(0.5*m_in*(v_ex**2))/abep_eff
            power_ionization=m_in*ionization_energy
            engine_power=(power_ionization+power_kinetic)*throttle

            if light==1:
                t=abep_thrust(a_in,v_ex,v,dens)*throttle
                solar_power= solar_panel*np.sin(np.pi*time_in_light/t_light)
            else:
                solar_power=0
                if soc>limit:
                    t=abep_thrust(a_in, v_ex, v, dens)
                else:
                    t=0
                    engine_power=0
        throttle_list.append(throttle)
        solar.append(solar_power)
        soc=battery(engine_power,solar_power, emax, soc_max, dod, soc, bat_eff, light, dt)
        soc_list.append(soc)
        nf=t-d
        dr=dt*((2*r**2)*nf*v/(gm*m))
        r=r+dr
        h=r-rt
        if h<=0:
            h=0
            altitudes.append(h)
            soc_list.append(soc)
            solar.append(solar_power)
            break
        v=np.sqrt(gm/r)
        altitudes.append(h)
    return altitudes,soc_list,solar,throttle_list

h=h_0
r=rs_0
v=v_0
t=ts_0
t_light=ts_0*light_fraction
t_shadow=ts_0*(1-light_fraction)
efficiency=abep_eff #ABEP process efficiency
a_in_opt=None
v_ex_opt=None
dr_min=float('inf')
max_power=solar_panel #maximum electrical power supplied in watts (restricted by solar panels)
a_in_range=np.arange(0.1*a_sat,0.81*a_sat,0.01*a_sat)
v_ex_range=np.arange(10000,31000,100)

#Density at the middle of the light and shadow phases of the first orbit
t_mid_light=t_light/2
t_mid_shadow=t_light+t_shadow/2
lat_light,lon_light=ground_point(2*np.pi*t_mid_light/ts_0,orbit_inclination,t_mid_light)
lat_shadow,lon_shadow=ground_point(2*np.pi*t_mid_shadow/ts_0,orbit_inclination,t_mid_shadow)
dens_light=density_nrlmsise(h,lat_light,lon_light,t_mid_light,f107,f107a,ap)
dens_shadow=density_nrlmsise(h,lat_shadow,lon_shadow,t_mid_shadow,f107,f107a,ap)

#Optimal values for ABEP setup
for j in v_ex_range:
    for a in a_in_range:
        #Light phase
        d_light=drag(dens_light,v,cd,a_sat)
        t_light_thrust=abep_thrust(a,j,v,dens_light)
        nf_light=t_light_thrust-d_light
        dr_light=t_light*((2*r**2)*nf_light*v/(gm*m))
        m_in_light=dens_light*v*a
        power_light=((0.5*m_in_light*(j**2))/efficiency)+(m_in_light*ionization_energy)

        #Shadow phase
        d_shadow=drag(dens_shadow,v,cd,a_sat)
        t_shadow_thrust=abep_thrust(a,j,v,dens_shadow)
        nf_shadow=t_shadow_thrust-d_shadow
        dr_shadow=t_shadow*((2*r**2)*nf_shadow*v/(gm*m))
        m_in_shadow=dens_shadow*v*a
        power_shadow=((0.5*m_in_shadow*(j**2))/efficiency)+(m_in_shadow*ionization_energy)

        dr_total=dr_light+dr_shadow
        p_avg_consumed=(power_light*t_light+power_shadow*t_shadow)/ts_0
        p_avg_gen=max_power*(2/np.pi)*light_fraction

        if power_light<=max_power and p_avg_consumed<=p_avg_gen and np.abs(dr_total)<dr_min:
            a_in_opt=a
            v_ex_opt=j
            dr_min=np.abs(dr_total)

print('Optimal values for ABEP design in this scenario are:\n'
      'Intake area:', a_in_opt, 'm²\n'
      'Exhausting velocity:', v_ex_opt, 'm/s\n'
      'The trajectory deviation in this case is:',dr_min/ts_0,'m/s(',dr_min/ts_0*24*3600,'m per day)\n')

altitudes_0,soc_0,solar_0,throttle_0=altitudes(h_0,sim_start_date,orbit_inclination,f107,f107a,ap,time_interval,dt,cd,a_sat,0,0,ionization_energy,abep_eff,light_fraction,solar_panel,emax,soc_max,dod,bat_eff,kp,ki,kd)
altitudes_fraction,soc_fraction,solar_fraction,throttle_fraction=altitudes(h_0,sim_start_date,orbit_inclination,f107,f107a,ap,time_interval,dt,cd,a_sat,a_in,v_ex,ionization_energy,abep_eff,light_fraction,solar_panel,emax,soc_max,dod,bat_eff,kp,ki,kd)
altitudes_optimal,soc_optimal,solar_optimal,throttle_optimal=altitudes(h_0,sim_start_date,orbit_inclination,f107,f107a,ap,time_interval,dt,cd,a_sat,a_in_opt,v_ex_opt,ionization_energy,abep_eff,light_fraction,solar_panel,emax,soc_max,dod,bat_eff,kp,ki,kd)


plt.plot(times[:len(altitudes_0)],altitudes_0,label='NO ABEP')
duty_percentage=int(light_fraction*100)
plt.plot(times[:len(altitudes_fraction)], altitudes_fraction, label=f'ABEP with Duty Cycle of {duty_percentage}% ')
plt.plot(times[:len(altitudes_optimal)], altitudes_optimal, label=f'Optimal ABEP parameters',linestyle='--')
plt.title('Satellite trajectories')
plt.xlabel('Time [s]')
plt.ylabel('Altitude [m]')
plt.legend()
plt.grid()
plt.show()

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)

ax1.axhline(y=soc_max, color='red', linestyle=':', label=f'Max SoC ({soc_max*100}%)')
ax1.axhline(y=soc_max - dod, color='red', linestyle='--', label=f'Min Safety Limit ({(soc_max-dod)*100}%)')
ax1.plot(times, soc_fraction, label=f'SoC ({duty_percentage}% Duty Cycle)', color='green')
ax1.plot(times[:len(soc_optimal)], soc_optimal, label='SoC (Optimal parameters)', color='#737876', alpha=0.5,linewidth=3)
ax1.set_title('Power Subsystem Dynamics')
ax1.set_ylabel('SoC Fraction [%]')
ax1.legend(loc='upper right')
ax1.grid(True)

ax2.plot(times, solar_fraction, label=f'Solar Power ({duty_percentage}% Duty Cycle)', color='goldenrod')
ax2.set_title('Solar Panel Power Generation')
ax2.set_xlabel('Time [s]')
ax2.set_ylabel('Power [W]')
ax2.legend(loc='upper right')
ax2.grid(True)
plt.show()

plt.plot(times[:len(throttle_fraction)],throttle_fraction,label=f'ABEP with Duty Cycle of {duty_percentage}% ')
plt.plot(times[:len(throttle_optimal)], throttle_optimal, label=f'Optimal ABEP parameters',linestyle='--')
plt.title('Throttle using')
plt.xlabel('Time [s]')
plt.ylabel('Percentage [%]')
plt.legend()
plt.grid()
plt.show()
