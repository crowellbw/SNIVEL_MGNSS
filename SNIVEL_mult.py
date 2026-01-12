#!/usr/bin/env python
import numpy
import math
import georinex as gr
import SNIVEL_orbits
import datetime
from SNIVEL_filedownloader import getbcorbit, getrinexhr, getsp3file
from SNIVEL_tools import azi_elev, klobuchar, ecef2lla, gpsweekdow, getklobucharvalues, niell, dxyz2dneu, printProgressBar, niell_wet
from SNIVEL_tools import writesac
import os
from scipy.optimize import lsq_linear
#####################################################################################
#SNIVEL.py
#This code will process the input files on the dates specified and produce velocities
#This uses the ionospheric free range combination to determine velocity
#Written by Brendan Crowell, University of Washington
#Last modified February 18, 2020
#Input files of testing sites and testing dates is required, the format is rather simple
#Follow the examples provided
#####################################################################################
event='hubbard'
c = 299792458.0 #speed of light
fL1 = 1575.42e6 #L1 frequency
fL2 = 1227.60e6 #L2 frequency
fL5 = 1176.45e6
wL1 = c/fL1 #L1 wavelength
wL2 = c/fL2 #L2 wavelength
wL5 = c/fL5
wL1R = 0.187136
wL2R = 0.240604
sitefile='sites_'+event+'.txt'
datefile='dates_'+event+'.txt'
#sampersec=1 #samples per second...this is now pulled from header
elevmask = 7 #elevation mask
clockdrift= 1e-7 #maximum clock drift rate
maxvel = 1 #the maximum velocity between samples. If 1 Hz, 1 == 1 m/s. At 5 Hz, 1 = 5 m/s
#####################################################################################
##Preprocessing
#This section reads in the RINEX, apriori locations and orbit files and forms an
#observable file in the output folder
#I suggest only running up to 30 minutes of data at a time. You can process an entire day
#but it will take awhile. To modify this, the last two columns in dates_process.txt
#have the start time and the number of minutes you wish to process. Remember to include enough
#pre-event time and to account for leap seconds. RINEX files are in GPS time and it is 18 s
#ahead of UTC as of Feb, 2020. I perform no corrections for leap seconds.
with open(sitefile, 'rt') as g:
    rows = (line.split() for line in g)
    for grow in rows:
        site = grow[0] #looping over sites to process
        with open(datefile, 'rt') as f:
                rows2 = (line.split() for line in f)
                for grow2 in rows2:
                        year = grow2[0] #looping over years and days of year to process
                        doy = grow2[1]
                        st = grow2[2]
                        nummin = grow2[3]
                        #print('Processing station ', site, ' on year and  day ', year,  doy)
                        if not os.path.exists('output'): #if output folder doesn't exist, make it
                            os.makedirs('output')
                        if not os.path.exists('output/sac/'+event): #if output folder doesn't exist, make it
                            os.makedirs('output/sac/'+event)
                        if not os.path.exists('output/sacfilt/'+event): #if output folder doesn't exist, make it
                            os.makedirs('output/sacfilt/'+event)
                        if not os.path.exists('output/fig/'+event): #if output folder doesn't exist, make it
                            os.makedirs('output/fig/'+event)
                        outfile = 'output/observables_' + site + '_' + doy + '_' + year + '.txt'
                        ffo = open(outfile,'w')
                        #obtain gps week and day of week for sp3 file download...not needed here
                        [gpsweek,gpsdow]=gpsweekdow(int(year),int(doy))
                        week = str(int(gpsweek)) #convert to strings
                        dow = str(int(gpsdow))
                        getsp3file(year, doy) #download sp3 file
                        getbcorbit(year, doy) #Download broadcast orbit
                        try:
                            getrinexhr(site, year, doy) #Download RINEX
                            obsfile = 'rinex_hr/' + site + doy + '0.' +  year[-2:] + 'o' #rinex file name
                            navfile = 'nav/GBM0MGXRAP_'+year+doy+'0000_01D_05M_ORB.SP3' #name of the nav file
                            #use teqc to convert the rinex to remove comments within and remove non gps satellites
                            #Also, the -st command sets the start time and +dm is the number of minutes to consider
                            os.system('./teqc -E -R -S -C -J -phc -st ' + st + ' +dm ' + nummin + ' ' + obsfile + ' > example.o')
                            header=gr.rinexheader('example.o')#read the RINEX header
                            (x0,y0,z0)=header['position'] #use the a priori location of the site from the RINEX header. If its really bad, you might want to change it
                            samfreq = header['interval'] #interval between observations
                            sampersec = int(1/float(samfreq)) #sampling rate
                            sampersec = 1/float(samfreq)
                            [latsta,lonsta,altsta]=ecef2lla(float(x0),float(y0),float(z0)) #station lat and lon are needed for klobuchar correction
                            print (site, latsta*180/math.pi, lonsta*180/math.pi, altsta)

                            [PRN, gpstsat, xpos, ypos, zpos, satclock] = SNIVEL_orbits.readsp3(navfile) #read the SP3 file, load data to arrays
                            obs = gr.load('example.o') #Load the RINEX file

                            L1 = obs['L1'].values#phase values
                            L2 = obs['L2'].values
                            L5 = obs['L5'].values
                            L6 = obs['L6'].values
                            L7 = obs['L7'].values
                            L8 = obs['L8'].values

                            
                            obs_time = obs.time.values #observation times
                            nt = len(obs_time) #number of observation times
                            svs = obs.sv #satellites observed
                            ns = len(svs) #number of satellites observed
                            for i in range (0, nt):
                                printProgressBar(i,nt, prefix = 'Writing Obs File:',suffix = 'Complete', length = 25)
                                gps_time = (numpy.datetime64(obs_time[i]) - numpy.datetime64('1980-01-06T00:00:00'))/ numpy.timedelta64(1, 's') #compute gps time, seconds from Jan 6, 1980
                                gps_sow = float(gps_time) - gpsweek*604800 #determine gps second of week
                                for j in range (0, ns):
                                    total_val = float(L1[i,j]) #if any of these 2 observables don't exist, don't record
                                    if (math.isfinite(total_val)):
                                        sv1 = svs.sv[j]
                                        if "G" in str(sv1.values):
                                            [x, y, z, cpred, rclock, rho, rpath] = SNIVEL_orbits.sp3interp(float(gps_time), str(sv1.values), PRN,  gpstsat, xpos*1000, ypos*1000, zpos*1000, satclock*1e-6, x0, y0, z0)
                                            if (rclock == 999999.9):
                                                pass
                                            else:
                                                [azi,elev]=azi_elev(x0,y0,z0,x,y,z) #compute azimuth and elevation angles. Broadcast orbits are good enough here
                                                Mdry=niell(elev,latsta*180/math.pi,altsta,int(doy))#this is the niell dry troposphere delay
                                                Mwet=niell_wet(elev,latsta*180/math.pi)#Niell wet tropospheric delay
                                                #rclock=(tr+tsv)*c #relativistic clock correction with broadcast clock correction
                                                #Reformat to strings to output to observation file
                                                lnl = fL1/(fL1+fL2)*(L1[i,j]*wL1+rclock)+fL2/(fL1+fL2)*(L2[i,j]*wL2+rclock)
                                                l1 = "{0:.5f}".format(float(lnl)) #L1 with clock corrections in meters
                                                rx0 = "{0:.9f}".format(float((x0-x)/rho)) #Direction cosine, x
                                                ry0 = "{0:.9f}".format(float((y0-y)/rho)) #Direction cosine, y
                                                rz0 = "{0:.9f}".format(float((z0-z)/rho)) #Direction cosine, z
                                                az = "{0:.2f}".format(float(azi)) #azimuth between receiver and satellite
                                                el = "{0:.2f}".format(float(elev)) #elevation angle between receiver and satellite
                                                rhotrue = "{0:.5f}".format(float(rho)) #true range between satellite and a priori position of station
                                                shd = "{0:.5f}".format(Mdry) #Niell slant hydrostatic delay
                                                swd = "{0:.5f}".format(Mwet) #Niell slant wet delay
                                                gpst = "{0:.2f}".format(float(gps_time)) #gps time, continuous seconds since Jan 6, 1980
                                                gpsw = "{0:.0f}".format(float(gpsweek)) #gps week
                                                gpss = "{0:.2f}".format(float(gps_sow)) #gps second of week
                                                svstrip = str(sv1.values)
                                                dxsat = "{0:.6f}".format(float((x0-x))) #distance between receiver and satellite in x
                                                dysat = "{0:.6f}".format(float((y0-y))) #distance between receiver and satellite in y
                                                dzsat = "{0:.6f}".format(float((z0-z))) #distance between receiver and satellite in z
                                                ffo.write(str(i)+' '+gpst+' '+gpsw+' '+gpss+' '+svstrip+' '+rx0+' '+ry0+' '+rz0+' '+l1+' '+az+' '+el+' '+shd+' '+dxsat+' '+dysat+' '+dzsat+' '+swd+'\n')
                                        if "E" in str(sv1.values):
                                            [x, y, z, cpred, rclock, rho, rpath] = SNIVEL_orbits.sp3interp(float(gps_time), str(sv1.values), PRN,  gpstsat, xpos*1000, ypos*1000, zpos*1000, satclock*1e-6, x0, y0, z0)
                                            if (rclock == 999999.9):
                                                pass
                                            else:
                                                [azi,elev]=azi_elev(x0,y0,z0,x,y,z) #compute azimuth and elevation angles. Broadcast orbits are good enough here
                                                Mdry=niell(elev,latsta*180/math.pi,altsta,int(doy))#this is the niell dry troposphere delay
                                                Mwet=niell_wet(elev,latsta*180/math.pi)#Niell wet tropospheric delay
                                                #rclock=(tr+tsv)*c #relativistic clock correction with broadcast clock correction
                                                #Reformat to strings to output to observation file
                                                lnl = fL1/(fL1+fL5)*(L1[i,j]*wL1+rclock)+fL5/(fL1+fL5)*(L5[i,j]*wL5+rclock)
                                                l1 = "{0:.5f}".format(float(lnl)) #L1 with clock corrections in meters
                                                rx0 = "{0:.9f}".format(float((x0-x)/rho)) #Direction cosine, x
                                                ry0 = "{0:.9f}".format(float((y0-y)/rho)) #Direction cosine, y
                                                rz0 = "{0:.9f}".format(float((z0-z)/rho)) #Direction cosine, z
                                                az = "{0:.2f}".format(float(azi)) #azimuth between receiver and satellite
                                                el = "{0:.2f}".format(float(elev)) #elevation angle between receiver and satellite
                                                rhotrue = "{0:.5f}".format(float(rho)) #true range between satellite and a priori position of station
                                                shd = "{0:.5f}".format(Mdry) #Niell slant hydrostatic delay
                                                swd = "{0:.5f}".format(Mwet) #Niell slant wet delay
                                                gpst = "{0:.2f}".format(float(gps_time)) #gps time, continuous seconds since Jan 6, 1980
                                                gpsw = "{0:.0f}".format(float(gpsweek)) #gps week
                                                gpss = "{0:.2f}".format(float(gps_sow)) #gps second of week
                                                svstrip = str(sv1.values)
                                                dxsat = "{0:.6f}".format(float((x0-x))) #distance between receiver and satellite in x
                                                dysat = "{0:.6f}".format(float((y0-y))) #distance between receiver and satellite in y
                                                dzsat = "{0:.6f}".format(float((z0-z))) #distance between receiver and satellite in z
                                                ffo.write(str(i)+' '+gpst+' '+gpsw+' '+gpss+' '+svstrip+' '+rx0+' '+ry0+' '+rz0+' '+l1+' '+az+' '+el+' '+shd+' '+dxsat+' '+dysat+' '+dzsat+' '+swd+'\n')
                                        if "R" in str(sv1.values):
                                            [x, y, z, cpred, rclock, rho, rpath] = SNIVEL_orbits.sp3interp(float(gps_time), str(sv1.values), PRN,  gpstsat, xpos*1000, ypos*1000, zpos*1000, satclock*1e-6, x0, y0, z0)
                                            if (rclock == 999999.9):
                                                pass
                                            else:
                                                [azi,elev]=azi_elev(x0,y0,z0,x,y,z) #compute azimuth and elevation angles. Broadcast orbits are good enough here
                                                Mdry=niell(elev,latsta*180/math.pi,altsta,int(doy))#this is the niell dry troposphere delay
                                                Mwet=niell_wet(elev,latsta*180/math.pi)#Niell wet tropospheric delay
                                                #rclock=(tr+tsv)*c #relativistic clock correction with broadcast clock correction
                                                #Reformat to strings to output to observation file
                                                lnl = 0.5625*(L1[i,j]*wL1R+rclock)+0.4375*(L2[i,j]*wL2R+rclock)
                                                l1 = "{0:.5f}".format(float(lnl)) #L1 with clock corrections in meters
                                                rx0 = "{0:.9f}".format(float((x0-x)/rho)) #Direction cosine, x
                                                ry0 = "{0:.9f}".format(float((y0-y)/rho)) #Direction cosine, y
                                                rz0 = "{0:.9f}".format(float((z0-z)/rho)) #Direction cosine, z
                                                az = "{0:.2f}".format(float(azi)) #azimuth between receiver and satellite
                                                el = "{0:.2f}".format(float(elev)) #elevation angle between receiver and satellite
                                                rhotrue = "{0:.5f}".format(float(rho)) #true range between satellite and a priori position of station
                                                shd = "{0:.5f}".format(Mdry) #Niell slant hydrostatic delay
                                                swd = "{0:.5f}".format(Mwet) #Niell slant wet delay
                                                gpst = "{0:.2f}".format(float(gps_time)) #gps time, continuous seconds since Jan 6, 1980
                                                gpsw = "{0:.0f}".format(float(gpsweek)) #gps week
                                                gpss = "{0:.2f}".format(float(gps_sow)) #gps second of week
                                                svstrip = str(sv1.values)
                                                dxsat = "{0:.6f}".format(float((x0-x))) #distance between receiver and satellite in x
                                                dysat = "{0:.6f}".format(float((y0-y))) #distance between receiver and satellite in y
                                                dzsat = "{0:.6f}".format(float((z0-z))) #distance between receiver and satellite in z
                                                ffo.write(str(i)+' '+gpst+' '+gpsw+' '+gpss+' '+svstrip+' '+rx0+' '+ry0+' '+rz0+' '+l1+' '+az+' '+el+' '+shd+' '+dxsat+' '+dysat+' '+dzsat+' '+swd+'\n')


                            ffo.close()
                            #####################################################################################
                            #Load the observables file, compute velocities
                            #Refer to section above about variable names
                            #####################################################################################
                            veloutfile = 'output/velocities_' + site + '_' + doy + '_' + year + '.txt'
                            ffo = open(veloutfile,'w')
                            a = numpy.loadtxt(outfile,dtype=str)
                            tind = a[:,0].astype(float)
                            gtime = a[:,1].astype(float)
                            svind = a[:,4]
                            shdcorr = a[:,11].astype(float)

                            rx = a[:,5].astype(float)
                            ry = a[:,6].astype(float)
                            rz = a[:,7].astype(float)
                            l1 = a[:,8].astype(float)
                            el = a[:,10].astype(float)
                            dxsat = a[:,12].astype(float)
                            dysat = a[:,13].astype(float)
                            dzsat = a[:,14].astype(float)
                            ub = numpy.zeros([1,4])
                            lb = numpy.zeros([1,4])
                            ub[0,0] = maxvel
                            lb[0,0] = -maxvel
                            ub[0,1] = maxvel
                            lb[0,1] = -maxvel
                            ub[0,2] = maxvel
                            lb[0,2] = -maxvel
                            ub[0,3] = clockdrift*c
                            lb[0,3] = -clockdrift*c

                            tstart = numpy.amin(tind)+1
                            tstop = numpy.amax(tind)
                            for i in range (int(tstart),int(tstop)+1):
                                a0 = numpy.where(tind == i-1)[0]
                                a1 = numpy.where(tind == i)[0]
                                l10 = l1[a0]
                                l11 = l1[a1]
                                sv0 = svind[a0]
                                sv1 = svind[a1]
                                dxsat0 = dxsat[a0]
                                dxsat1 = dxsat[a1]
                                dysat0 = dysat[a0]
                                dysat1 = dysat[a1]
                                dzsat0 = dzsat[a0]
                                dzsat1 = dzsat[a1]
                                rx0 = rx[a0]
                                rx1 = rx[a1]
                                ry0 = ry[a0]
                                ry1 = ry[a1]
                                rz0 = rz[a0]
                                rz1 = rz[a1]

                                el1 = el[a1]

                                G = list() #Green's function
                                W = list() #weight matrix
                                Vdat = list() #variometric data
                                if ((gtime[a1[0]]-gtime[a0[0]])  < 1/sampersec+0.005):
                                    for j in range (0, len(sv1)):
                                        asv = numpy.where(sv0 == sv1[j])[0]
                                        if (len(asv)>0 and el1[j] > elevmask):
                                            dran0 = math.sqrt(math.pow(dxsat0[int(asv)],2)+math.pow(dysat0[int(asv)],2)+math.pow(dzsat0[int(asv)],2))
                                            dran1 = math.sqrt(math.pow(dxsat1[j],2)+math.pow(dysat1[j],2)+math.pow(dzsat1[j],2))
                                            dran = dran1-dran0
                                            nl = l11[j]-l10[int(asv)]-dran
                                            varvalL = [nl] #variometric value
                                            print(varvalL)
                                            Grow = [rx1[j], ry1[j], rz1[j], 1] #row of Green's function
                                            Wrow = [el1[j]]
                                            W.append(Wrow)
                                            G.append(Grow) #append the row into Green's matrix
                                            Vdat.append(nl)

                                    Winv = numpy.asarray(W)
                                    Winv = numpy.diagflat(Winv)
                                    Ginv = numpy.asarray(G) #convert to numpy array
                                    Vinv = numpy.asarray(Vdat)

                                    WV = numpy.matmul(numpy.matmul(numpy.transpose(Ginv),Winv),Vinv)
                                    GWGT = numpy.matmul(numpy.transpose(Ginv),numpy.matmul(Winv,Ginv))
                                    S = lsq_linear(GWGT, WV.flatten(), bounds=(lb.flatten(), ub.flatten()), lsmr_tol='auto')
                                    [dn,de,du]=dxyz2dneu(S.x[0],S.x[1],S.x[2],latsta*180/math.pi,lonsta*180/math.pi)
                                    gpst = "{0:.2f}".format(float(gtime[a1[0]]))
                                    nvel = "{0:.5f}".format(float(dn)*sampersec)
                                    evel = "{0:.5f}".format(float(de)*sampersec)
                                    uvel = "{0:.5f}".format(float(du)*sampersec)
                                    ffo.write(str(i)+' '+gpst+' '+nvel+' '+evel+' '+uvel+'\n')

                            ffo.close()
                            writesac(veloutfile, site, latsta*180/math.pi, lonsta*180/math.pi, doy, year, 1/sampersec, event)
                            print ('Station ', site, ' complete')
                        except Exception:
                            print ('Station ', site, ' not available on date ', str(year), ' ', str(doy))
