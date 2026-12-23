import numpy as np
import matplotlib
import os
from matplotlib import pyplot as plt
import math
import random
import time
import types
from skhep.math.vectors import LorentzVector, Vector3D
from scipy import interpolate
from matplotlib import gridspec
from numba import jit
from particle import Particle
from pathlib import Path
import sys, inspect

sys.path.insert(1, os.path.join(os.path.dirname(os.path.realpath(
                inspect.getfile(inspect.currentframe()))), "/home/souvik/codes/darkcast_chiral/"))
import darkcast_scalar as darkcast  

import RHN_decay as ndec

##############################################
##############################################
#  Utilitiy Class
##############################################
##############################################

class Utility():

    ###############################
    #  Hadron Masses, lifetimes etc
    ###############################

    def charges(self, pid):
        if   pid in ["11", "13", "15"]: return -1
        elif pid in ["-11", "-13", "-15"]: return 1
        elif pid in ["2212"]: return 1
        elif pid in ["-2212"]: return 1
        elif pid in ["211", "321", "411", "431"]: return 1
        elif pid in ["-211", "-321", "-411", "-431"]: return -1
        else: return 0
        
    def masses(self,pid,mass=0):
        if   pid in ["2112","-2112"]: return 0.938
        elif pid in ["2212","-2212"]: return 0.938
        elif pid in ["211" ,"-211" ]: return 0.13957
        elif pid in ["321" ,"-321" ]: return 0.49368
        elif pid in ["310" ,"130"  ]: return 0.49761
        elif pid in ["111"         ]: return 0.135
        elif pid in ["221"         ]: return 0.547
        elif pid in ["331"         ]: return 0.957
        elif pid in ["3122","-3122"]: return 1.11568
        elif pid in ["3222","-3222"]: return 1.18937
        elif pid in ["3112","-3112"]: return 1.19745
        elif pid in ["3322","-3322"]: return 1.31486
        elif pid in ["3312","-3312"]: return 1.32171
        elif pid in ["3334","-3334"]: return 1.67245
        elif pid in ["113"         ]: return 0.77545
        elif pid in ["223"         ]: return 0.78266
        elif pid in ["333"         ]: return 1.019461
        elif pid in ["213" ,"-213" ]: return 0.77545
        elif pid in ["411" ,"-411" ]: return 1.86961
        elif pid in ["421" ,"-421" ]: return 1.86484
        elif pid in ["431" ,"-431" ]: return 1.96830
        elif pid in ["4122","-4122"]: return 2.28646
        elif pid in ["511" ,"-511" ]: return 5.27961
        elif pid in ["521" ,"-521" ]: return 5.27929
        elif pid in ["531" ,"-531" ]: return 5.36679
        elif pid in ["541" ,"-541" ]: return 6.2749
        elif pid in ["4"   ,"-4"   ]: return 1.5
        elif pid in ["5"   ,"-5"   ]: return 4.5
        elif pid in ["11"  ,"-11"  ]: return 0.000511
        elif pid in ["13"  ,"-13"  ]: return 0.105658
        elif pid in ["15"  ,"-15"  ]: return 1.777
        elif pid in ["22"          ]: return 0
        elif pid in ["23"          ]: return 91.
        elif pid in ["24"  ,"-24"  ]: return 80.4
        elif pid in ["25"          ]: return 125.
        elif pid in ["0"           ]: return mass
        elif pid in ["443"         ]: return 3.096
        elif pid in ["100443"      ]: return 3.686
        elif pid in ["553"         ]: return 9.460
        elif pid in ["100553"      ]: return 10.023
        elif pid in ["200553"      ]: return 10.355
        elif pid in ["313", "-313" ]: return 0.895 ######
        elif pid in ["323", "-323" ]: return 0.892 ######
        elif pid in ["311", "-311" ]: return 0.497 ######
        
        elif pid in ["12","-12","14","-14","16","-16"]:  return 0

    def ctau(self,pid):
        if   pid in ["2112","-2112"]: tau = 10**8
        elif pid in ["2212","-2212"]: tau = 10**8
        elif pid in ["211","-211"  ]: tau = 2.603*10**-8
        elif pid in ["321","-321"  ]: tau = 1.238*10**-8
        elif pid in ["310"         ]: tau = 8.954*10**-11
        elif pid in ["130"         ]: tau = 5.116*10**-8
        elif pid in ["3122","-3122"]: tau = 2.60*10**-10
        elif pid in ["3222","-3222"]: tau = 8.018*10**-11
        elif pid in ["3112","-3112"]: tau = 1.479*10**-10
        elif pid in ["3322","-3322"]: tau = 2.90*10**-10
        elif pid in ["3312","-3312"]: tau = 1.639*10**-10
        elif pid in ["3334","-3334"]: tau = 8.21*10**-11
        return 3*10**8 * tau


    def widths(self, pid):
        """
        Retrieve particle widths from scikit-particle API

        Parameters
        ----------
        pid:  int / str
            The PDG ID for which to request width

        Returns
        -------
        Particle width as float
        """
        try:
            width = Particle.from_pdgid(int(pid)).width
        except:
            width = 0.0
            print('WARNING '+str(pid)+' width not obtained from scikit-particle, returning 0')
        return width*1e-3 if width!=None else 0.0

    ###############################
    #  Import Function
    ###############################

    def readfile(self,filename):
        """
        Function that reads a table in a .txt file and converts it to a numpy array

        Parameters
        ----------
        filename:  str
            The name/path of the file to be read

        Returns
        -------
        The recovered table as a numpy array
        """
        array = []
        with open(filename) as f:
            for line in f:
                if line[0]=="#":continue
                words = [float(elt.strip()) for elt in line.split( )]
                array.append(words)
        return np.array(array)

    ###############################
    #  Reading/Plotting Particle Tables
    ###############################

    def table2contourinput(self,data,idz=2):
        """
        Convert a table into input for contour plot

        Parameters
        ----------
        data: [[float]]
            The table to be converted
        idz: int
            Read z values in data from the column with index idz
        Returns
        -------
            Three numpy arrays corresponding to read x, y and z values
        """
        ntotal=len(data)
        ny=sum( 1 if d[0]==data[0][0] else 0 for d in data)
        nx=sum( 1 if d[1]==data[0][1] else 0 for d in data)
        xval = [data[ix*ny,0] for ix in range(nx)]
        yval = [data[iy,1] for iy in range(ny)]
        zval = [ [ data[ix*ny+iy,idz] for iy in range(ny) ] for ix in range(nx)]
        return np.array(xval),np.array(yval),np.array(zval)

    def extend_to_low_pt(self, list_t, list_p, list_w, ptmatch=0.5, navg=2):
        """
        Function to extend spectrum to low pT

        Parameters
        ----------
        list_t: [float]
            List of angles w.r.t z-axis
        list_p: [float]
            List of momenta
        list_w: [float]
            List of weights
        ptmatch: float
            Match pt at this scale
        navg: int
            Number of logt to average over

        Returns
        -------
            List of resulting weights
        """
        # round lists and ptmatch(so that we can easily search them)
        list_t = [round(t,3) for t in list_t]
        list_p = [round(p,3) for p in list_p]
        l10ptmatch = round(round(np.log10(ptmatch)/0.05)*0.05,3)

        # for each energy, get 1/theta^2 * dsigma/dlog10theta, which should be constant
        logps = np.linspace(1+0.025,5-0.025,80)
        values = {}
        for logp in logps:
            rlogp = round(logp,3)
            rlogts = [round(l10ptmatch - rlogp + i*0.05,3) for i in range(-navg,navg+1)]
            vals = [list_w[(list_p==rlogp)*(list_t==rlogt)][0]/(10**rlogt)**2 for rlogt in rlogts]
            values[rlogp] = np.mean(vals)

        # using that, let's extrapolate to lower pT
        list_wx = []
        for logt, logp, w in zip(list_t, list_p, list_w):
            rlogp, rlogt = round(logp,3), round(logt,3)
            if  logt>l10ptmatch-logp-2.5*0.05 or logp<1:list_wx.append(w)
            else:list_wx.append(values[rlogp]*(10**rlogt)**2)

        #return results
        return list_wx

    def read_list_momenta_weights(self, filenames, filetype="txt", extend_to_low_pt_scale=None):
        """
        Function to read file and return momenta, weights

        Parameters
        ----------
        filenames: [str]
            List of strings containing the input filepaths w/o/ datatype suffix.
            Files typically stored under files/hadrons/
        filetype: str
            The suffix of the input filename(s) datatype w/o/ ".", e.g. "txt"
        extend_to_low_pt_scale: float / None
            Scale ptmatch for computing weights using extend_to_low_pt
        Returns
        -------
            List of log10 of angle w.r.t z-axis,
            list of log10 of momentum,
            numpy array of xs values
        """

        if type(filenames) == str: filenames=[filenames]
        list_xs = []
        for filename in filenames:
            # if not Path(filename).is_file(): continue #change
            if filetype=="txt": list_logth, list_logp, weights = self.readfile(filename).T
            elif filetype=="npy": list_logth, list_logp, weights = np.load(filename)
            else: print ("ERROR: cannot read file type")
            if extend_to_low_pt_scale is not None: weights = self.extend_to_low_pt(list_logth, list_logp, weights, ptmatch=extend_to_low_pt_scale)
            list_xs.append(weights)
        return list_logth, list_logp, np.array(list_xs).T

    def convert_list_to_momenta(self,filenames,mass,filetype="txt",nsample=1,preselectioncut=None, nocuts=False, extend_to_low_pt_scale=None):
        """
        Function that converts input files under files/hadrons/ into meson spectra

        Parameters
        ----------
        filenames: [str]
            List of strings containing the input filepaths w/o/ datatype suffix.
            Files typically stored under files/hadrons/
        mass: float
            The mass of the considered particle
        filetype: str
            Datatype suffix for filenames, w/o/ dot, e.g. "txt"
        nsample: int
            Number of Monte Carlo samples to add into particles, and to divide weights by
        preselectioncuts: str / None
            Expression defining cuts to be used e.g. "th<0.01 and p>100"
        nocuts: bool
            Flag whether to skip applying cuts
        extend_to_low_pt_scale: float, None
            Scale ptmatch for computing weights using extend_to_low_pt

        Returns
        -------
            Particles as LorentzVectors and an array of weights
        """
        #read file
        list_logth, list_logp, list_xs = self.read_list_momenta_weights(filenames=filenames, filetype=filetype, extend_to_low_pt_scale=None)

        particles, weights = [], []
        for logth,logp,xs in zip(list_logth,list_logp, list_xs):

            if nocuts==False and max(xs) < 10.**-6: continue
            p  = 10.**logp
            th = 10.**logth
            pt = p * np.sin(th)

            if nocuts==False and preselectioncut is not None:
                if not eval(preselectioncut): continue

            for n in range(nsample):
                phi= self.rng.uniform(-math.pi,math.pi)
                fth = 10**self.rng.uniform(-0.025, 0.025)
                fp  = 10**self.rng.uniform(-0.025, 0.025)

                th_sm=th*fth
                p_sm=p*fp

                en = math.sqrt(p_sm**2+mass**2)
                pz = p_sm*np.cos(th_sm)
                pt = p_sm*np.sin(th_sm)
                px = pt*np.cos(phi)
                py = pt*np.sin(phi)
                part=LorentzVector(px,py,pz,en)

                particles.append(part)
                weights.append([w/float(nsample) for w in xs])

        return particles, np.array(weights)

    def get_hist_list(self, tx, px, weights, prange):
        """
        Fetch the contents of a 2D histo given in terms of angles and momenta in list format

        Parameters
        ----------
        tx: numpy array of floats
            Values for the angle w.r.t. z-axis, for producing the 2D grid
        px: numpy array of floats
            Momentum values for producing the 2D grid
        weights: numpy array of floats
            Weights for each entry in the histo
        prange: [[float,float,float],[float,float,float]]
            Lists of min, max and num for t (prange[0]) and p (prange[1])

        Returns
        -------
            Lists of angles w.r.t z-axis, momenta and weights
        """

        # define histogram
        tmin, tmax, tnum = prange[0]
        pmin, pmax, pnum = prange[1]
        t_edges = np.logspace(tmin, tmax, num=tnum+1)
        p_edges = np.logspace(pmin, pmax, num=pnum+1)
        t_centers = np.logspace(tmin+0.5*(tmax-tmin)/float(tnum), tmax-0.5*(tmax-tmin)/float(tnum), num=tnum)
        p_centers = np.logspace(pmin+0.5*(pmax-pmin)/float(pnum), pmax-0.5*(pmax-pmin)/float(pnum), num=pnum)

        # fill histogram
        w, t_edges, p_edges = np.histogram2d(tx, px, weights=weights,  bins=(t_edges, p_edges))

        # convert back to list
        list_t, list_p, list_w = [], [], []
        for it,t in enumerate(t_centers):
            for ip,p in enumerate(p_centers):
                list_t.append(np.log10 ( t_centers[it] ) )
                list_p.append(np.log10 ( p_centers[ip] ) )
                list_w.append(w[it][ip])

        # return
        return list_t,list_p,list_w


    def make_spectrumplot(self, list_t, list_p, list_w, prange=[[-5, 0, 100],[ 0, 4, 80]], vmin=None, vmax=None):
        """
        A colormap spectrum in terms of z-axis angles and momenta

        Parameters
        ----------
        list_t: [float]
            List of angles w.r.t z-axis
        list_p: [float]
            List of momenta
        list_w: [float]
            List of weights
        prange: [[float,float,float],[float,float,float]]
            Lists of min, max and num for t (prange[0]) and p (prange[1])
        vmin: float
            Value mapped to 0 for the color map. See matplotlib.colors.LogNorm
        vmax: float
            Value mapped to 1 for the color map. See matplotlib.colors.LogNorm

        Returns
        -------
            Pyplot object
        """
        matplotlib.rcParams.update({'font.size': 15})
        fig = plt.figure(figsize=(7,5.5))

        #get plot
        tmin, tmax, tnum = prange[0]
        pmin, pmax, pnum = prange[1]
        ticks = np.array([[np.linspace(10**(j),10**(j+1),9)] for j in range(-7,6)]).flatten()
        ticks = [np.log10(x) for x in ticks]
        ticklabels = np.array([[r"$10^{"+str(j)+"}$","","","","","","","",""] for j in range(-7,6)]).flatten()

        ax = plt.subplot(1,1,1)
        h=ax.hist2d(x=list_t,y=list_p,weights=list_w,
                    bins=[tnum,pnum],range=[[tmin,tmax],[pmin,pmax]],
                    norm=matplotlib.colors.LogNorm(vmin=vmin, vmax=vmax), cmap="rainbow",
        )
        fig.colorbar(h[3], ax=ax)
        ax.set_xlabel(r"angle wrt. beam axis $\theta$ [rad]")
        ax.set_ylabel(r"momentum $p$ [GeV]")
        ax.set_xticks(ticks)
        ax.set_xticklabels(ticklabels)
        ax.set_yticks(ticks)
        ax.set_yticklabels(ticklabels)
        ax.set_xlim(tmin, tmax)
        ax.set_ylim(pmin, pmax)
        return plt

    # def convert_to_hist_list(self,momenta,weights, do_plot=False, filename=None, prange=[[-5, 0, 100],[ 0, 4, 80]], vmin=None, vmax=None):
    #     """
    #     Convert list of momenta to 2D histogram, and plot

    #     Parameters
    #     ----------
    #     momenta: [LorentzVector] / ndarray of length 4 or 2
    #         List of 4-momenta
    #     weights: numpy array of floats
    #         Weights for each entry in the histo
    #     do_plot: bool
    #         Flag whether to produce a spectrum plot based on the resulting lists or not
    #     filename: str / None
    #         Output filename for saving results
    #     prange: [[float,float,float],[float,float,float]]
    #         Lists of min, max and num for t (prange[0]) and p (prange[1])
    #     vmin: float
    #         Value mapped to 0 for the color map. See matplotlib.colors.LogNorm
    #     vmax: float
    #         Value mapped to 1 for the color map. See matplotlib.colors.LogNorm

    #     Returns
    #     -------
    #         If do_plot, return pyplot object first, then lists of angles w.r.t z-axis, momenta
    #         and weights. If do_plot false, only return the lists.
    #     """

    #     #preprocess data
    #     if type(momenta[0])==LorentzVector:
    #         tx = np.array([np.arctan(mom.pt/mom.pz) for mom in momenta])
    #         px = np.array([mom.p for mom in momenta])
    #     elif type(momenta) == np.ndarray and len(momenta[0]) == 4:
    #         tx = np.array([math.pi/2 if zp==0 else np.arctan(np.sqrt(xp**2+yp**2)/zp) for xp,yp,zp,_ in momenta])
    #         px = np.array([np.sqrt(xp**2+yp**2+zp**2) for xp,yp,zp,_ in momenta])
    #     elif type(momenta) == np.ndarray and len(momenta[0]) == 2:
    #         tx, px = momenta.T
    #     else:
    #         print ("Error: momenta provided in unknown format!")

    #     # get_hist_list in
    #     list_t, list_p, list_w = self.get_hist_list(tx, px, weights, prange=prange )

    #     # save file ?
    #     if filename is not None:
    #         print ("save data to file:", filename)
    #         np.save(filename,[list_t,list_p,list_w])

    #     # plot ?
    #     if do_plot:
    #         plt=self.make_spectrumplot(list_t, list_p, list_w, prange, vmin=vmin, vmax=vmax)
    #         return plt, list_t,list_p,list_w
    #     else:
    #         return list_t,list_p,list_w




##############################################
##############################################
#  Model Class
##############################################
##############################################

class Model(Utility):

    def __init__(self,name, mzp=100, gBL =0.01, path="./"):
        self.model_name = name
        self.dsigma_der_coupling_ref = None
        self.dsigma_der = None
        self.dEdx_coupling_ref= None
        self.dEdx = None
        self.recoil_max = "1e10"
        self.lifetime_coupling_ref = None
        self.lifetime_function = None
        self.br_mode=None
        self.br_functions = {}
        self.br_finalstate = {}
        self.production = {}
        self.modelpath = path
        self. mzp = mzp
        self.gBL = gBL

    ###############################
    #  Interaction Rate dsigma/dER
    ###############################

    def set_dsigma_drecoil_1d(self, dsigma_der, recoil_max="1e10", coupling_ref=1):
        """
        Set the cross section differential in recoil energy

        Parameters
        ----------
        dsigma_der: string
            Expression for the differential cross section d sigma / d E_r, with E_r the recoil energy
        recoil_max: string
            Expression for the maximum recoil value
        coupling_ref: float
            Reference coupling values. In most cases the xsec as a function of coupling g
            can be written as xsec(g) = xsec(g*) g*^2 / g^2 for some reference coupling g*

        Returns
        -------
            None
        """
        self.dsigma_der = dsigma_der
        self.dsigma_der_coupling_ref=coupling_ref
        self.recoil_max = recoil_max

    def set_dsigma_drecoil_2d(self, dsigma_der, recoil_max="1e10" ):
        """
        Set the cross section differential in recoil energy, w/o/ using/assuming a reference coupling

        Parameters
        ----------
        dsigma_der: string
            Expression for the differential cross section d sigma / d E_r, with E_r the recoil energy
        recoil_max: string
            Expression for the maximum recoil value

        Returns
        -------
            None
        """
        self.dsigma_der = dsigma_der
        self.dsigma_der_coupling_ref=None
        self.recoil_max = recoil_max

    def get_sigmaint(self, mass, coupling, energy, ermin, ermax):
        """
        Find interaction cross section

        Parameters
        ----------
        mass: float
            Particle mass, included implicitly in the expression self.dsigma_der
        coupling: float
            Coupling strength, included implicitly in the expression self.dsigma_der
        energy: float
            Incoming particle energy, included implicitly in the expression self.dsigma_der
        ermin: float
            Minimum particle energy
        ermax: float
            Maximum particle energy

        Returns
        -------
            None
        """
        minrecoil, maxrecoil = ermin, min(eval(self.recoil_max), ermax)
        nrecoil, sigma = 20, 0
        l10ermin, l10ermax = np.log10(minrecoil), np.log10(maxrecoil)
        dl10er = (l10ermax-l10ermin)/float(nrecoil)
        # df  = df / dx * dx = df/dx * dlog10x * x * log10
        for recoil in np.logspace(l10ermin+0.5*dl10er, l10ermax-0.5*dl10er, nrecoil):
            sigma += eval(self.dsigma_der) * recoil
        sigma *=  dl10er * np.log(10)
        return sigma
    

    def get_sigmaints(self, mass, couplings, energy, ermin, ermax):
        """
        Handle to different get_sigmaint use cases depending on dsigma_der and dsigma_der_coupling_ref values

        Parameters
        ----------
        mass: float
            Particle mass
        couplings: numpy array
            The couplings to scan over
        energy: float
            Incoming particle energy
        ermin: float
            Minimum particle energy
        ermax: float
            Maximum particle energy

        Returns
        -------
            Interaction cross sections for each coupling as a list of floats
        """
        if self.dsigma_der==None:
            print ("No interaction rate specified. You need to specify interaction rate first!")
            return 10**10
        elif self.dsigma_der_coupling_ref is None:
            sigmaints = [self.get_sigmaint(mass, coupling, energy, ermin, ermax) for coupling in couplings]
            return sigmaints
        else:
            sigmaint_ref = self.get_sigmaint(mass, self.dsigma_der_coupling_ref, energy, ermin, ermax)
            sigmaints = [ sigmaint_ref * coupling**2 / self.dsigma_der_coupling_ref**2  for coupling in couplings]
            return sigmaints
            
        
    def lambda_mix(self, coupling, mass):
        g, m = self.gBL, mass
        mz = self.mzp
        vBL = mz/ (2 * g)
        v = 246
        sth = coupling
        cth = math.sqrt(1 - sth**2)
        mh1, mh2 = self.masses("25"), m
        lam1 = mh2**2 * sth**2 / (2 * v**2) + mh1**2 * cth**2 / (2 * v**2)
        lam2 = mh1**2 * sth**2 / (2 * vBL**2) + mh2**2 * cth**2 / (2 * vBL**2)
        lam12 = (mh1**2 - mh2**2) * sth * cth / (v * vBL) 
        t1, t2 = 3 * lam1 * v * sth**2 * cth**2, 3 * lam2 * vBL * sth * cth**2 
        t12 = (lam12/3) * (v * cth**3 + vBL * sth**3)  
        return t1 + t2 + t12
    
    ###############################
    #  Ionization
    ###############################
    
    def set_dEdx(self, dEdx, coupling_ref=1, K=0.307075):
        self.dEdx = dEdx
        self.dEdx_coupling_ref = coupling_ref
        self.K = K
        
    def get_dEdx_ref(self, mass, coupling, energy):
        K = self.K
        return eval(self.dEdx)
        
    def get_dEdx(self, mass, couplings, energy):
        K = self.K
        dEdx_ref = self.get_dEdx_ref(mass, self.dEdx_coupling_ref, energy)
        dEdx = [ dEdx_ref * coupling**2 / self.dEdx_coupling_ref**2  for coupling in couplings]
        return dEdx

    ###############################
    #  Lifetime
    ###############################

    def set_ctau_1d(self,filename, coupling_ref=1):
        """
        Set up ctau values read from model-specific input tables

        Parameters
        ----------
        filename: str
            The name of the file under modelpath to read ctau values from
        coupling_ref: float
            Reference coupling values

        Returns
        -------
            None
        """
        data=self.readfile(self.modelpath+filename).T
        self.ctau_coupling_ref=coupling_ref
        self.ctau_function=interpolate.interp1d(data[0], data[1],fill_value="extrapolate")

    def set_ctau_2d(self,filename):
        """
        Set up ctau values read from model-specific input tables, depending on mass and coupling (hence 2d)

        Parameters
        ----------
        filename: str
            The name of the file under modelpath to read ctau values from

        Returns
        -------
            None
        """
        data=self.readfile(self.modelpath+filename).T
        self.ctau_coupling_ref=None
        #try:
        #    self.ctau_function=interpolate.interp2d(data[0], data[1], data[2], kind="linear",fill_value="extrapolate")
        #except:
        nx = len(np.unique(data[0]))
        ny = int(len(data[0])/nx)
        self.ctau_function=interpolate.interp2d(data[0].reshape(nx,ny).T[0], data[1].reshape(nx,ny)[0], data[2].reshape(nx,ny).T, kind="linear",fill_value="extrapolate")

    def get_ctau(self,mass,coupling, Ncast=False, N=0):
        if Ncast:
            modelN = ndec.Calculate(N)
            ctau = modelN.Nctau(mass, coupling)
            return ctau
        else:
            if self.ctau_function==None:
                print ("No lifetime specified. You need to specify lifetime first!")
                return 10**10
            elif self.ctau_coupling_ref is None:
                return self.ctau_function(mass,coupling)[0]
            else:
                return self.ctau_function(mass) / coupling**2 *self.ctau_coupling_ref**2

    ###############################
    #  BR
    ###############################

    def set_br_1d(self,modes, filenames, finalstates=None):
        """
        Set up a decay modes via branching fractions.
        The 1D decay modes's br functions take mass as input argument.

        Parameters
        ----------
        modes: [str]
            List of strings indicating decay modes i.e. final state particles, e.g. ["e_e","mu_mu"]
        filenames: [str]
            List of strings indicating br table input filenames, w/ datatype suffix
        finalstates: [[int,int]] / [None]
            Table of PDG IDs corresponding to the final state particles of each decay mode

        Returns
        -------
            None
        """
        self.br_mode="1D"
        self.br_functions = {}
        if finalstates==None: finalstates=[None for _ in modes]
        for channel, filename, finalstate in zip(modes, filenames, finalstates):
            data = self.readfile(self.modelpath+filename).T
            function = interpolate.interp1d(data[0], data[1],fill_value="extrapolate")
            self.br_functions[channel] = function
            self.br_finalstate[channel] = finalstate

    def set_br_2d(self,modes,filenames, finalstates=None):
        """
        Set up a decay modes via branching fractions.
        The 2D decay modes's br functions take mass and coupling as input arguments.

        Parameters
        ----------
        modes: [str]
            List of strings indicating decay modes i.e. final state particles, e.g. ["e_e","mu_mu"]
        filenames: [str]
            List of strings indicating br table input filenames, w/ datatype suffix
        finalstates: [[int,int]] / [None]
            Table of PDG IDs corresponding to the final state particles of each decay mode

        Returns
        -------
            None
        """
        self.br_mode="2D"
        self.br_functions = {}
        if finalstates==None: finalstates=[None for _ in modes]
        for channel, filename, finalstate in zip(modes, filenames, finalstates):
            data = self.readfile(self.modelpath+filename).T
            #try:
            #    function = interpolate.interp2d(data[0], data[1], data[2], kind="linear",fill_value="extrapolate")
            #except:
            nx = len(np.unique(data[0]))
            ny = int(len(data[0])/nx)
            function = interpolate.interp2d(data[0].reshape(nx,ny).T[0], data[1].reshape(nx,ny)[0], data[2].reshape(nx,ny).T, kind="linear",fill_value="extrapolate")
            self.br_functions[channel] = function
            self.br_finalstate[channel] = finalstate

    def get_br(self,mode,mass,coupling=1, N=0, Ncast=False):
        """
        Fetch the branching fraction functions stored into a class instance

        Parameters
        ----------
        
        mode: string / None
            Channel for which to fetch the branching fraction function
        mass: float
            The particle mass
        coupling: float
            Optional coupling strength value for 2D br_mode

        Returns
        -------
            Dictionary of branching fraction functions, with channel/mode strings as keys
        """
        if Ncast and mode==None:
            modelN = ndec.Calculate(N)
            return modelN.NBR(mass, modelN.visible_states)
        else:
            if self.br_mode==None:
                print ("No branching fractions specified. You need to specify branching fractions first!")
                return 0
            elif mode not in self.br_functions.keys():
                print ("No branching fractions into ", mode, " specified. You need to specify BRs for this channel!")
                return 0
            elif self.br_mode == "1D":
                return self.br_functions[mode](mass)
            elif self.br_mode == "2D":
                return self.br_functions[mode](mass, coupling)[0]


    ###############################
    #  Production
    ###############################

    def add_production_2bodydecay(self, pid0, pid1, br, generator, energy, nsample_had=1, nsample=1, label=None, massrange=None, scaling=2, preselectioncut=None):
        """
        Introduce a 2-body decay production mode, from a SM initial state to a SM+exotic final state

        Parameters
        ----------
        pid0: string
            The PDG ID of the initial state particle
        pid1: string
            The PDG ID of the SM decay product
        br: str / types.FunctionType
            The expression to be computed
        generator: [str]
            List of predictions to consider, e.g. ['EPOSLHC', 'SIBYLL', ...]
        energy: str
            Collider sqrt(S) in TeV
        nsample_had: int
            Number of Monte Carlo samples to consider for mother hadrons,
            see nsample in convert_list_to_momenta
        nsample: int
            Number of Monte Carlo samples to add into particles, and to divide weights by
        label: str / None
            Label for the production mode, serves as key for production dict.
            Default to initial state PDG ID if None
        massrange: [float,float]
            Lower and upper limit for masses to consider
        scaling: float / str
            If float, the scaling power if cross section at a given coupling estimated according
            to its ratio to a reference coupling, with the ratio raised to the scaling power.
            Alternatively e.g. "manual", see get_production_scaling
        preselectioncuts: str / None
            Expression defining cuts to be used e.g. "th<0.01 and p>100"

        Returns
        -------
            None
        """
        if label is None: label=pid0
        if type(generator)==str: generator=generator
        if type(br       )==str: br=br.replace("'pid0'","'"+str(pid0)+"'").replace("'pid1'","'"+str(pid1)+"'")
        self.production[label]= {"type": "2body", "pid0": pid0, "pid1": pid1, "pid2": None, "br": br, "production": generator, "energy": energy, "nsample_had": nsample_had, "nsample": nsample, "massrange": massrange, "scaling": scaling, "preselectioncut": preselectioncut, "integration": None}


    def add_production_3bodydecay(self, pid0, pid1, pid2, br, generator, energy, nsample_had=1, nsample=1, label=None, massrange=None, scaling=2, preselectioncut=None, integration="dq2dcosth"):
        """
        Introduce a 3-body decay production mode, where a SM initial state decays into a SM particle + 2 exotic particles of the same kind

        Parameters
        ----------
        pid0: string
            The PDG ID of the initial state particle
        pid1: string
            The PDG ID of the SM decay product
        pid2: string
            The PDG ID of the other decay product, "0" for exotic
        br: str / types.FunctionType
            The expression to be computed
        generator: [str]
            List of predictions to consider, e.g. ['EPOSLHC', 'SIBYLL', ...]
        energy: str
            Collider sqrt(S) in TeV
        nsample_had: int
            Number of Monte Carlo samples to consider for mother hadrons,
            see nsample in convert_list_to_momenta
        nsample: int
            Number of Monte Carlo samples to add into particles, and to divide weights by
        label: str / None
            Label for the production mode, serves as key for production dict.
            Default to initial state PDG ID if None
        massrange: [float,float]
            Lower and upper limit for masses to consider
        scaling: float / str
            If float, the scaling power if cross section at a given coupling estimated according
            to its ratio to a reference coupling, with the ratio raised to the scaling power.
            Alternatively e.g. "manual", see get_production_scaling
        preselectioncuts: str, None
            Expression defining cuts to be used e.g. "th<0.01 and p>100"

        Returns
        -------
            None
        """
        if label is None: label=pid0
        if type(generator)==str: generator=generator
        if type(br       )==str: br=br.replace("'pid0'","'"+str(pid0)+"'").replace("'pid1'","'"+str(pid1)+"'").replace("'pid2'","'"+str(pid2)+"'")
        self.production[label]= {"type": "3body", "pid0": pid0, "pid1": pid1, "pid2": pid2, "br": br, "production": generator, "energy": energy, "nsample_had": nsample_had, "nsample": nsample, "massrange": massrange, "scaling": scaling, "preselectioncut": preselectioncut, "integration": integration}

    def add_production_mixing(self, pid, mixing, generator, energy, label=None, massrange=None, scaling=2):
        """
        Introduce mixing as a production mode

        Parameters
        ----------
        pid: string
            The PDG ID of the particle with which the mixing occurs
        mixing: str / types.FunctionType
            The expression to be computed
        generator: [str]
            List of predictions to consider, e.g. ['EPOSLHC', 'SIBYLL', ...]
        energy: str
            Collider sqrt(S) in TeV
        label: str / None
            Label for the production mode, serves as key for production dict.
            Default to PDG ID if None
        massrange: [float,float]
            Lower and upper limit for masses to consider
        scaling: float / str
            If float, the scaling power if cross section at a given coupling estimated according
            to its ratio to a reference coupling, with the ratio raised to the scaling power.
            Alternatively e.g. "manual", see get_production_scaling

        Returns
        -------
            None
        """
        if label is None: label=pid
        if type(generator)==str: generator=[generator]
        if type(mixing   )==str: mixing=mixing.replace("'pid'","'"+str(pid)+"'")
        self.production[label]= {"type": "mixing", "pid0": pid, "mixing": mixing, "production": generator, "energy": energy, "massrange": massrange, "scaling": scaling}

    def add_production_direct(self, label, energy, configuration=None, coupling_ref=1, condition="True", masses=None, scaling=2):
        """
        Introduce a mode of direct production

        Parameters
        ----------
        label: str
            Label for the production mode, e.g. "Brem". Serves as key for production dict.
            Expect to find model-specific tables under model/direct/*/label_*.txt
        energy: str
            Collider sqrt(S) in TeV
        coupling_ref: float
            Reference coupling value
        condition: str / [str]
            The condition specifying the production
        masses: [float]
            Particle masses to consider
        scaling: float / str
            If float, the scaling power if cross section at a given coupling estimated according
            to its ratio to a reference coupling, with the ratio raised to the scaling power.
            Alternatively e.g. "manual", see get_production_scaling

        Returns
        -------
            None
        """
        if condition == None: condition='1'
        if type(condition) in [float, int]: condition=str(condition)
        if type(condition) == str: condition=[condition]
        if configuration == None: configuration=label
        if type(configuration)==str: configuration=[configuration]
        if (len(configuration)>1) and (len(condition)>1): print ("You can only have multiple conditions OR multiple configurations!")
        production = condition if len(condition)>1 else configuration
        self.production[label]= {"type": "direct", "energy": energy, "masses": masses, "scaling": scaling, "coupling_ref": coupling_ref, "production": production, "configuration": configuration, "condition": condition}

    def get_production_scaling(self, key, mass, coupling, coupling_ref):
        """
        Scaling factor for estimating a coupling-dependent quantity based on its ratio to a
        reference coupling, raised to some scaling power

        Parameters
        ----------
        key: str
            The production dictionary key corresponding to this mode
        mass: float
            Particle mass, included implicitly via eval statements
        coupling: float
            The coupling value at which to estimate the result
        coupling_ref: float
            Reference coupling value

        Returns
        -------
            The resulting factor as a float
        """
        scaling = self.production[key]["scaling"]
        if self.production[key]["type"] in ["2body","3body"]:
            if scaling == "manual":
                return eval(self.production[key]["br"], {"self":self, "np":np, "mass":mass, "coupling":coupling})/eval(self.production[key]["br"], {"self":self, "np":np, "mass":mass, "coupling":coupling_ref})
            else: return (coupling/coupling_ref)**scaling
        if self.production[key]["type"] == "mixing":
            if scaling == "manual":
                return eval(self.production[key]["mixing"], {"coupling":coupling})**2/eval(self.production[key]["mixing"], {"coupling":coupling_ref})**2
            else: return (coupling/coupling_ref)**scaling
        if self.production[key]["type"] == "direct":
            return (coupling/coupling_ref)**scaling


class Foresee(Utility):

    def __init__(self, path="../../"):
        self.model = None
        self.shortlived = {"321": 20, "-321": 20, "321": 20,  }
        self.selection = "np.sqrt(x.x**2 + x.y**2)< 1"
        self.length = 5
        self.luminosity = 3000
        self.distance = 480
        self.channels = None
        self.dirpath = path

    ###############################
    #  Reading/Plotting Particle Tables
    ###############################

    # convert a table into input for contour plot
    def table2contourinput(self,data,idz=2):
        ntotal=len(data)
        ny=sum( 1 if d[0]==data[0][0] else 0 for d in data)
        nx=sum( 1 if d[1]==data[0][1] else 0 for d in data)
        xval = [data[ix*ny,0] for ix in range(nx)]
        yval = [data[iy,1] for iy in range(ny)]
        zval = [ [ data[ix*ny+iy,idz] for iy in range(ny) ] for ix in range(nx)]
        return np.array(xval),np.array(yval),np.array(zval)
        
    # function to extend spectrum to low pT
    def extend_to_low_pt(self, list_t, list_p, list_w, ptmatch=0.5, navg=2):

        # round lists and ptmatch(so that we can easily search them)
        list_t = [round(t,3) for t in list_t]
        list_p = [round(p,3) for p in list_p]
        l10ptmatch = round(round(np.log10(ptmatch)/0.05)*0.05,3)

        # for each energy, get 1/theta^2 * dsigma/dlog10theta, which should be constant
        logps = np.linspace(1+0.025,5-0.025,80)
        values = {}
        for logp in logps:
            rlogp = round(logp,3)
            rlogts = [round(l10ptmatch - rlogp + i*0.05,3) for i in range(-navg,navg+1)]
            vals = [list_w[(list_p==rlogp)*(list_t==rlogt)][0]/(10**rlogt)**2 for rlogt in rlogts]
            values[rlogp] = np.mean(vals)

        # using that, let's extrapolate to lower pT
        list_wx = []
        for logt, logp, w in zip(list_t, list_p, list_w):
            rlogp, rlogt = round(logp,3), round(logt,3)
            if  logt>l10ptmatch-logp-2.5*0.05 or logp<1:list_wx.append(w)
            else:list_wx.append(values[rlogp]*(10**rlogt)**2)

        #return results
        return list_wx

    # function that converts input file into meson spectrum
    def convert_list_to_momenta(self,filename,mass, filetype="txt",luminosity=3000, nsample=1,preselectioncut=None, nocuts=False, mincount=0, extend_to_low_pt_scale=None):
        if filetype=="txt":
            list_logth, list_logp, list_xs = self.readfile(filename).T
        elif filetype=="npy":
            list_logth, list_logp, list_xs = np.load(filename)
        else:
            print ("ERROR: cannot read file type")
        if extend_to_low_pt_scale is not None:
            list_xs = self.extend_to_low_pt(list_logth, list_logp, list_xs, ptmatch=extend_to_low_pt_scale)

        particles, weights = [], []
        for logth,logp,xs in zip(list_logth,list_logp, list_xs):

            # if nocuts==False and
            if xs < mincount/(luminosity*1000): continue
            p  = 10.**logp
            th = 10.**logth
            pt = p * np.sin(th)

            if nocuts==False and preselectioncut is not None:
                if not eval(preselectioncut): continue

            for n in range(nsample):
                phi= random.uniform(-math.pi,math.pi)
                fth = 10**np.random.uniform(-0.025, 0.025, 1)[0]
                fp  = 10**np.random.uniform(-0.025, 0.025, 1)[0]

                th_sm=th*fth
                p_sm=p*fp

                en = math.sqrt(p_sm**2+mass**2)
                pz = p_sm*np.cos(th_sm)
                pt = p_sm*np.sin(th_sm)
                px = pt*np.cos(phi)
                py = pt*np.sin(phi)
                part=LorentzVector(px,py,pz,en)

                particles.append(part)
                weights.append(xs/float(nsample))

        return particles,weights
    
    # convert list of momenta to 2D histogram, and plot
    def convert_to_hist_list(self,momenta,weights,luminosity=3000, do_plot=False, filename=None, do_return=False, prange=[[-5, 0, 100],[0, 4, 80]], vmin=None, vmax=None, cmap="hsv"):

        #get data
        tmin, tmax, tnum = prange[0]
        pmin, pmax, pnum = prange[1]
        t_edges = np.logspace(tmin, tmax, num=tnum+1)
        p_edges = np.logspace(pmin, pmax, num=pnum+1)

        tx = [np.arctan(mom.pt/mom.pz) for mom in momenta]
        px = [mom.p for mom in momenta]

        w, t_edges, p_edges = np.histogram2d(tx, px, weights=weights,  bins=(t_edges, p_edges))

        t_centers = np.logspace(tmin+0.5*(tmax-tmin)/float(tnum), tmax-0.5*(tmax-tmin)/float(tnum), num=tnum)
        p_centers = np.logspace(pmin+0.5*(pmax-pmin)/float(pnum), pmax-0.5*(pmax-pmin)/float(pnum), num=pnum) 

        list_t = []
        list_p = []
        list_w = []

        for it,t in enumerate(t_centers):
            for ip,p in enumerate(p_centers):
                list_t.append(np.log10 ( t_centers[it] ) )
                list_p.append(np.log10 ( p_centers[ip] ) )
                list_w.append(w[it][ip])

        if filename is not None:
            print ("save data to file:", filename)
            np.save(filename,[list_t,list_p,list_w])
        if do_plot==False:
            return list_t,list_p,list_w

        #get plot
        ticks = np.array([[np.linspace(10**(j),10**(j+1),9)] for j in range(-7,6)]).flatten()
        ticks = [np.log10(x) for x in ticks]
        ticklabels = np.array([[r"$10^{"+str(j)+"}$","","","","","","","",""] for j in range(-7,6)]).flatten()
        matplotlib.rcParams.update({'font.size': 15})
        #fig = plt.figure(figsize=(8,5.5))
        fig = plt.figure(figsize=(8,8))
        ax = plt.subplot(1,1,1)
        num = [w*luminosity*1000 for w in list_w]
        h=ax.hist2d(x=list_t,y=list_p,weights=num,
                    bins=[tnum,pnum],range=[[tmin,tmax],[pmin,pmax]],
                    norm=matplotlib.colors.LogNorm(vmin=vmin, vmax=vmax), cmap=cmap#"rainbow",
        )
        c=fig.colorbar(h[3], ax=ax)
        ax.set_xlabel(r"angle with beam axis $\theta$ [rad]")
        ax.set_ylabel(r"momentum $p$ [GeV]")
        ax.set_xticks(ticks)
        ax.set_xticklabels(ticklabels)
        ax.set_yticks(ticks)
        ax.set_yticklabels(ticklabels)
        ax.set_xlim(tmin, tmax)
        ax.set_ylim(pmin, pmax)
        c.set_label(r'$\sigma$ [pb / bin]', labelpad=2, rotation=90, fontsize=18)

        return plt, list_t,list_p,list_w

    # show 2d hadronspectrum
    def get_spectrumplot(self, luminosity=3000, pid="0", particle=r"$\Z'$--", generator="EPOSLHC", energy="14", prange=[[-6, 0, 120],[ 0, 5, 50]], vmin=0.5e12, vmax=0.5e16, mincount=0):
        dirname = self.dirpath + "files/hadrons/"+energy+"TeV/"+generator+"/"
        filename = dirname+generator+"_"+energy+"TeV_"+pid+".txt"
        p,w = self.convert_list_to_momenta(filename,mass=self.masses(pid), luminosity=luminosity, mincount=mincount)
        plt,_,_,_ =self.convert_to_hist_list(p,w,luminosity, do_plot=True, prange=prange, vmin=vmin, vmax=vmax)
        plt.title(particle+generator)
        return plt

    ###############################
    #  Model
    ###############################

    def set_model(self,model):
        self.model = model
        

    ###############################
    #  LLP production
    ###############################

    def get_decay_prob(self, pid, momentum):

        # return 1 when decaying promptly
        if pid not in ["211","-211","321","-321","310","130"]: return 1

        # lifetime and kinematics
        ctau = self.ctau(pid)
        theta=math.atan(momentum.pt/momentum.pz)
        dbarz = ctau * momentum.pz / momentum.m
        dbart = ctau * momentum.pt / momentum.m

        # probability to decay in beampipe
        if pid in ["130", "310"]:
            ltan, ltas, rpipe = 140., 20., 0.05
            if (theta < 0.017/ltas): probability = 1.- np.exp(- ltan/dbarz)
            elif (theta < 0.05/ltas): probability = 1.- np.exp(- ltas/dbarz)
            else: probability = 1.- np.exp(- rpipe /dbart)
        if pid in ["321","-321","211","-211"]:
            ltas, rpipe = 20., 0.05
            if (theta < 0.05/ltas): probability = 1.- np.exp(- ltas/dbarz)
            else: probability = 1.- np.exp(- rpipe /dbart)
        return probability

    def twobody_decay(self, p0, m0, m1, m2, phi, costheta):
        """
        function that decays p0 > p1 p2 and returns p1,p2
        """

        #get axis of p0
        zaxis=Vector3D(0,0,1)
        rotaxis=zaxis.cross(p0.vector).unit()
        rotangle=zaxis.angle(p0.vector)

        #energy and momentum of p2 in the rest frame of p0
        energy1   = (m0*m0+m1*m1-m2*m2)/(2.*m0)
        energy2   = (m0*m0-m1*m1+m2*m2)/(2.*m0)
        momentum1 = math.sqrt(energy1*energy1-m1*m1)
        momentum2 = math.sqrt(energy2*energy2-m2*m2)

        #4-momentum of p1 and p2 in the rest frame of p0
        en1 = energy1
        pz1 = momentum1 * costheta
        py1 = momentum1 * math.sqrt(1.-costheta*costheta) * np.sin(phi)
        px1 = momentum1 * math.sqrt(1.-costheta*costheta) * np.cos(phi)
        p1=LorentzVector(-px1,-py1,-pz1,en1)
        if rotangle!=0: p1=p1.rotate(rotangle,rotaxis)

        en2 = energy2
        pz2 = momentum2 * costheta
        py2 = momentum2 * math.sqrt(1.-costheta*costheta) * np.sin(phi)
        px2 = momentum2 * math.sqrt(1.-costheta*costheta) * np.cos(phi)
        p2=LorentzVector(px2,py2,pz2,en2)
        if rotangle!=0: p2=p2.rotate(rotangle,rotaxis)

        #boost p2 in p0 restframe
        p1_=p1.boost(-1.*p0.boostvector)
        p2_=p2.boost(-1.*p0.boostvector)
        return p1_,p2_

    def decay_in_restframe_2body(self, br, m0, m1, m2, nsample):

        # prepare output
        particles, weights = [], []

        #create parent 4-vector
        p_mother=LorentzVector(0,0,0,m0)

        #MC sampling of angles
        for i in range(nsample):
            cos =random.uniform(-1.,1.)
            phi =random.uniform(-math.pi,math.pi)
            p_1,p_2=self.twobody_decay(p_mother,m0,m1,m2,phi,cos)
            particles.append(p_2)
            weights.append(br/nsample)

        return particles,weights

    def decay_in_restframe_3body(self, br, coupling, m0, m1, m2, m3, nsample):

        # prepare output
        particles, weights = [], []

        #create parent 4-vector
        p_mother=LorentzVector(0,0,0,m0)

        #integration boundary
        q2min,q2max = (m2+m3)**2,(m0-m1)**2
        cthmin,cthmax = -1 , 1
        mass = m3

        #numerical integration
        integral=0
        for i in range(nsample):

            #Get kinematic Variables
            q2 = random.uniform(q2min,q2max)
            cth = random.uniform(-1,1)
            th = np.arccos(cth)
            q  = math.sqrt(q2)

            #decay meson and V
            cosQ =cth
            phiQ =random.uniform(-math.pi,math.pi)
            cosM =random.uniform(-1.,1.)
            phiM =random.uniform(-math.pi,math.pi)
            p_1,p_q=self.twobody_decay(p_mother,m0 ,m1,q  ,phiM,cosM)
            p_2,p_3=self.twobody_decay(p_q     ,q  ,m2,m3 ,phiQ,cosQ)

            #branching fraction
            brval  = eval(br)
            brval *= (q2max-q2min)*(cthmax-cthmin)/float(nsample)

            #save
            particles.append(p_3)
            weights.append(brval)

        return particles,weights

    def get_llp_spectrum(self, mass, coupling, luminosity=3000, channels=None, do_plot=False, save_file=True, print_stats=False, path="model/direct/", do_return=False,
                         stat_cuts="p.pz>100. and p.pt/p.pz<0.1/480.", unit="TeV", form=".txt", mincount=0, vmin=None, vmax=None, prange=[[-5, 0, 100],[0, 4, 80]], cmap="hsv",
                          ):

        # prepare output
        model = self.model
        if channels is None: channels = [key for key in model.production.keys()]
        momenta_lab_all, weights_lab_all = [], []
        dirname = self.model.modelpath+"model/LLP_spectra/"
        if not os.path.exists(dirname): os.mkdir(dirname)
        ad_weights_lab_all = []

        # loop over channels
        for key in model.production.keys():

            # selected channels only
            if key not in channels: continue

            # summary statistics
            weight_sum, weight_sum_f=0,0
            momenta_lab, weights_lab = [LorentzVector(0,0,-mass,mass)], [0]

            # 2 body decays
            if model.production[key]["type"]=="2body":
            
                # load details of decay channel
                pid0, pid1, br, generator =  model.production[key]["pid0"], model.production[key]["pid1"], model.production[key]["br"], model.production[key]["production"]
                energy, nsample, massrange = model.production[key]["energy"], model.production[key]["nsample"], model.production[key]["massrange"]
                scaling, preselectioncut = model.production[key]["scaling"], model.production[key]["preselectioncut"]
                                
                if massrange is not None:
                    if mass<massrange[0] or mass>massrange[1]: continue
                    
                if self.masses(pid0) <= self.masses(pid1, mass) + mass: continue

                # load mother particle spectrum
                filename = self.dirpath + "files/hadrons/"+energy+unit+"/"+generator+"/"+generator+"_"+energy+unit+"_"+pid0+form
                momenta_mother, weights_mother = self.convert_list_to_momenta(filename,mass=self.masses(pid0),  preselectioncut=preselectioncut, luminosity=luminosity, mincount=mincount)

                # get sample of LLP momenta in the mother's rest frame
                m0, m1, m2 = self.masses(pid0), self.masses(pid1,mass), mass
                momenta_llp, weights_llp = self.decay_in_restframe_2body(eval(br), m0, m1, m2, nsample)
                
                # loop through all mother particles, and decay them
                for p_mother, w_mother in zip(momenta_mother, weights_mother):
                    # if mother is shortlived, add factor that requires them to decay before absorption
                    w_decay = self.get_decay_prob(pid0, p_mother)
                    for p_llp,w_lpp in zip(momenta_llp, weights_llp):
                        p_llp_lab=p_llp.boost(-1.*p_mother.boostvector)
                        momenta_lab.append(p_llp_lab)
                        weights_lab.append(w_mother*w_lpp*w_decay)
                        # statistics
                        weight_sum+=w_mother*w_lpp*w_decay
                        if print_stats:
                            p = p_llp_lab
                            if eval(stat_cuts): weight_sum_f+=w_mother*w_lpp*w_decay

            # 3 body decays
            if model.production[key]["type"]=="3body":

                # load details of decay channel
                pid0, pid1, pid2, br = model.production[key]["pid0"], model.production[key]["pid1"], model.production[key]["pid2"], model.production[key]["br"]
                generator, energy, nsample, massrange = model.production[key]["production"], model.production[key]["energy"], model.production[key]["nsample"], model.production[key]["massrange"]
                if massrange is not None:
                    if mass<massrange[0] or mass>massrange[1]: continue
                if self.masses(pid0) <= self.masses(pid1, mass) + self.masses(pid2, mass) + mass: continue

                # load mother particle
                filename = self.dirpath + "files/hadrons/"+energy+unit+"/"+generator+"/"+generator+"_"+energy+unit+"_"+pid0+form
                momenta_mother, weights_mother = self.convert_list_to_momenta(filename,mass=self.masses(pid0), luminosity=luminosity, mincount=mincount)

                # get sample of LLP momenta in the mother's rest frame
                m0, m1, m2, m3= self.masses(pid0), self.masses(pid1,mass), self.masses(pid2,mass), mass
                momenta_llp, weights_llp = self.decay_in_restframe_3body(br, coupling, m0, m1, m2, m3, nsample)

                # loop through all mother particles, and decay them
                for p_mother, w_mother in zip(momenta_mother, weights_mother):
                    # if mother is shortlived, add factor that requires them to decay before absorption
                    w_decay = self.get_decay_prob(pid0, p_mother)
                    for p_llp,w_lpp in zip(momenta_llp, weights_llp):
                        p_llp_lab=p_llp.boost(-1.*p_mother.boostvector)
                        momenta_lab.append(p_llp_lab)
                        weights_lab.append(w_mother*w_lpp*w_decay)
                        # statistics
                        weight_sum+=w_mother*w_lpp*w_decay
                        if print_stats:
                            p = p_llp_lab
                            if eval(stat_cuts): weight_sum_f+=w_mother*w_lpp*w_decay

            # mixing with SM particles
            if model.production[key]["type"]=="mixing":
                if mass>1.699: continue
                pid, mixing = model.production[key][1], model.production[key][2]
                generator, energy, massrange = model.production[key][3], model.production[key][4], model.production[key][5]
                if massrange is not None:
                    if mass<massrange[0] or mass>massrange[1]: continue
                filename = self.dirpath + "files/hadrons/"+energy+"TeV/"+generator+"/"+generator+"_"+energy+"TeV_"+pid+form
                momenta_mother, weights_mother = self.convert_list_to_momenta(filename,mass=self.masses(pid), luminosity=luminosity, mincount=mincount)
                mixing_angle = eval(mixing)
                for p_mother, w_mother in zip(momenta_mother, weights_mother):
                    momenta_lab.append(p_mother)
                    weights_lab.append(w_mother*mixing_angle**2)
                    channels.append("mixing")
                    # statistics
                    weight_sum+=w_mother*mixing_angle**2
                    if print_stats:
                        p = p_mother
                        if eval(stat_cuts): weight_sum_f+=w_mother*mixing_angle**2

            # direct production
            if model.production[key]["type"]=="direct":
                #load info
                label, energy, coupling_ref = key, model.production[key][1], model.production[key][2]
                condition, masses =  model.production[key][3], model.production[key][4]
                #determined mass benchmark below / above mass
                if mass<masses[0] or mass>masses[-1]: continue
                mass0, mass1 = 0, 1e10
                for xmass in masses:
                    if xmass<=mass and xmass>mass0: mass0=xmass
                    if xmass> mass and xmass<mass1: mass1=xmass
                #load benchmark data
                filename0=self.model.modelpath+path+energy+unit+"/"+label+"_"+energy+unit+"_"+str(mass0)+form
                filename1=self.model.modelpath+path+energy+unit+"/"+label+"_"+energy+unit+"_"+str(mass1)+form
                try:
                    momenta_llp0, weights_llp0 = self.convert_list_to_momenta(filename0,mass=mass0,nocuts=True,luminosity=luminosity, mincount=mincount)
                    momenta_llp1, weights_llp1 = self.convert_list_to_momenta(filename1,mass=mass1,nocuts=True, luminosity=luminosity, mincount=mincount)
                except:
                    print ("did not find file:", filename0, "or", filename1)
                    continue
                #loop over particles
                eps=1e-6
                for p, w_lpp0, w_lpp1 in zip(momenta_llp0, weights_llp0, weights_llp1):
                    if   condition is not None and eval(condition)==0: continue
                    elif condition is None: factor=1
                    else: factor = eval(condition)
                    w_lpp = w_lpp0 + (w_lpp1-w_lpp0)/(mass1-mass0)*(mass-mass0)
                    momenta_lab.append(p)
                    weights_lab.append(w_lpp*coupling**2/coupling_ref**2*factor)
                    # statistics
                    weight_sum+=w_lpp*coupling**2/coupling_ref**2*factor
                    if print_stats:
                        if eval(stat_cuts): weight_sum_f+=w_lpp*coupling**2/coupling_ref**2*factor

            #return statistcs
            if save_file==True:
                filenamesave = dirname+energy+unit+"_"+key+"_"+model.production[key]["type"]+"_m_"+str(mass)+".npy"
                self.convert_to_hist_list(momenta_lab, weights_lab, do_plot=False, filename=filenamesave)
            if print_stats:
                print (key, "{:.2e}".format(weight_sum),"{:.2e}".format(weight_sum_f))
            for p,w in zip(momenta_lab, weights_lab):
                momenta_lab_all.append(p)
                weights_lab_all.append(w)
                ad_weights_lab_all.append(w)
                channels.append("direct")
                
        if do_return: return self.convert_to_hist_list(momenta_lab_all, ad_weights_lab_all, luminosity = luminosity, do_plot=False)

        #return
        if do_plot: return self.convert_to_hist_list(momenta_lab_all, ad_weights_lab_all, luminosity = luminosity, do_plot=do_plot,
                                                     prange=prange, vmin=vmin, vmax=vmax, cmap=cmap)[0]
        


    
       

    ###############################
    #  Counting Events
    ###############################

    def set_detector(
            self,distance=480,
            selection="np.sqrt(x.x**2 + x.y**2)< 1",
            length=5,
            luminosity=3000,
            channels=None,
            numberdensity=3.754e+29, scale = 1,
            ermin=0.03,
            ermax=1, mzp=100,
            unit="TeV", is_integrated = [], name = "U1", 
        ):
        self.distance=distance
        self.selection=selection
        self.length=length
        self.luminosity=luminosity
        self.channels=channels
        self.numberdensity=numberdensity
        self.ermin=ermin
        self.ermax=ermax
        self.unit=unit
        self.is_integrated=is_integrated
        self.scale=scale
        self.name = name
        self.slpw = {}
        # self.mzp = mzp
        
    def pz_cut(self, unit):
        if unit == "TeV": return 100   # LLP1/2, in GeV
        else: return 0                # SHiP, in GeV

    def event_passes(self,momentum):
        # obtain 3-momentum
        p=Vector3D(momentum.px,momentum.py,momentum.pz)
        # get position of
        x=float(self.distance/p.z)*p
        if type(x) is np.ndarray: x=Vector3D(x[0],x[1],x[2])
        # check if it passes
        if eval(self.selection) and p.z>self.pz_cut(self.unit): return True
        else:return False
        
    
    def coup_event(self, mass, energy, N=1, couplings=np.logspace(-8,-3,51),
        modes=None, #g=0.01,
        nsample=1, U=1e-3, sample=1, mN = 1/4,
        preselectioncuts="th<0.01",
        coup_ref=1, 
        extend_to_low_pt_scales={},
        ):
        
        self.N = N
        model = self.model
        modelN = ndec.Calculate(N)
        
        mNs = [1000, 1000, 1000]
        mNs[N-1] = mN
        rhns = {1:"Ne_Ne", 2:"Nmu_Nmu", 3:"Ntau_Ntau"}
        
        mN1, mN2, mN3 =  mNs[0]*mass, mNs[1]*mass, mNs[2]*mass
        
        modelD = darkcast.Model(self.name, Y1 = mN1, Y2 = mN2, Y3 = mN3, cN=False, cZ=True, mZ=model.mzp)
        
        brN = modelN.NBR(mN*mass, modelN.visible_states)
        
        ctau = modelN.Nctau(mN*mass, U)
        nsignal = 0
        
        if modes is None: modes = [key for key in model.production.keys()]
        for key in model.production.keys():
            if key not in extend_to_low_pt_scales: extend_to_low_pt_scales[key] = None
            
        p1s = self.decay_in_restframe_2body(1, mass, mass*mN, mass*mN, sample)[0]
        
        brs = [modelD.bfrac(rhns[self.N], mass, xH=0, th=coup, g=model.gBL) for coup in couplings]
        couplingfacs = [coup**2 for coup in couplings]
        
        for key in modes:
            dirname = self.model.modelpath+"model/LLP_spectra/"
            filename=dirname+energy+self.unit+"_"+key+"_"+model.production[key]["type"]+"_m_"+str(mass)+".npy"
                                
            # try Load Flux file
            try:
                
                particles_llp,weights_llp=self.convert_list_to_momenta(filename=filename, mass=mass,
                    filetype="npy",luminosity=self.luminosity, nsample=nsample, 
                    preselectioncut=None)
    
            except:
                # print ("Warning: file "+filename+" not found")
                continue
            
            for p,w in zip(particles_llp,weights_llp):
                if w==0: continue
                for p1 in p1s:
                    p1lab = p1.boost(-1.*p.boostvector)
                    p2lab = p - p1lab #p2.boost(-1.*p.boostvector)
                    # check if event passes
                    if not (self.event_passes(p1lab) or self.event_passes(p2lab)): continue
                    # weight of this event
                    weight_event = w*self.luminosity*1000./sample
                    if key in self.is_integrated: weight_event = weight_event*(self.luminosity/1000)
                    
                    if self.event_passes(p1lab):
                        dbar1 = ctau*p1lab.p/(mass*mN)
                        prob_decay1 = math.exp(-(self.distance)/dbar1)-math.exp(-(self.distance+self.length)/dbar1)
                        nsignal += weight_event * prob_decay1 * brN 
                        
                    if self.event_passes(p2lab):
                        dbar2 = ctau*p2lab.p/(mass*mN)
                        prob_decay2 = math.exp(-(self.distance)/dbar2)-math.exp(-(self.distance+self.length)/dbar2)
                        nsignal += weight_event * prob_decay2 * brN 
            
        # setup different couplings to scan over
        nsignals = [nsignal*brs[ic]*couplingfacs[ic] for ic in range(len(couplings))]
                
                            
        return nsignals, couplings
    
    
    def mix_event(self, mass, energy, N=1,
        modes=None, coup = 1e-4, Us=[1e-3],
        nsample=1, sample=1, mN = 1/4, #g=0.01,
        preselectioncuts="th<0.01",
        coup_ref=1, 
        extend_to_low_pt_scales={},
        ):
        
        self.N = N
        model = self.model
        modelN = ndec.Calculate(N)
        self.Us = Us
        
        mNs = [1000, 1000, 1000]
        mNs[N-1] = mN
        rhns = {1:"Ne_Ne", 2:"Nmu_Nmu", 3:"Ntau_Ntau"}
        
        mN1, mN2, mN3 =  mNs[0]*mass, mNs[1]*mass, mNs[2]*mass
        
        modelD = darkcast.Model(self.name, Y1 = mN1, Y2 = mN2, Y3 = mN3, cN=False, cZ=True, mZ=model.mzp)
        
        brN = modelN.NBR(mN*mass, modelN.visible_states)
        
        ctaus = modelN.Nctau(mN*mass, Us)
        
        if modes is None: modes = [key for key in model.production.keys()]
        for key in model.production.keys():
            if key not in extend_to_low_pt_scales: extend_to_low_pt_scales[key] = None
        
        nsignals = np.zeros(len(Us))
        br = modelD.bfrac(rhns[self.N], mass, xH=0, th=coup, g=model.gBL)
        p1s = self.decay_in_restframe_2body(1, mass, mass*mN, mass*mN, sample)[0]
        
        # setup different couplings to scan over
        
        for key in modes:
            
            couplingfac = coup**2 #model.get_production_scaling(key, mass, coup, coup_ref)
            dirname = self.model.modelpath+"model/LLP_spectra/"
            filename=dirname+energy+self.unit+"_"+key+"_"+model.production[key]["type"]+"_m_"+str(mass)+".npy"
            # loop over production modes
            # try Load Flux file
            try:
                    
                particles_llp,weights_llp=self.convert_list_to_momenta(filename=filename, mass=mass,
                    filetype="npy",luminosity=self.luminosity, nsample=nsample, 
                    preselectioncut=None)
        
            except:
                # print ("Warning: file "+filename+" not found")
                
                continue
            
            #loop over particles, and record probablity to decay in volume
            for p,w in zip(particles_llp,weights_llp):
                if w==0: continue
                # weight of this event
                weight_event = w*self.luminosity*1000./sample
                if key in self.is_integrated: weight_event = weight_event*self.luminosity/1000
                
                for p1 in p1s:
                    p1lab = p1.boost(-1.*p.boostvector)
                    p2lab = p - p1lab #p2.boost(-1.*p.boostvector)
                    # check if event passes
                    if not (self.event_passes(p1lab) or self.event_passes(p2lab)): continue
                
                    # if self.event_passes(p1lab):
                    #     for iU, U in enumerate(Us):
                    #         ctau = ctaus[iU]  
                    #         dbar1 = ctau*p1lab.p/(mass*mN)
                    #         prob_decay1 = math.exp(-(self.distance)/dbar1)-math.exp(-(self.distance+self.length)/dbar1)
                    #         nsignals[iU] += weight_event * prob_decay1 * brN * br * couplingfac
                        
                    # if self.event_passes(p2lab):
                    #     for iU, U in enumerate(Us):
                    #         ctau = ctaus[iU] 
                    #         dbar2 = ctau*p2lab.p/(mass*mN)
                    #         prob_decay2 = math.exp(-(self.distance)/dbar2)-math.exp(-(self.distance+self.length)/dbar2)
                    #         nsignals[iU] += weight_event * prob_decay2 * brN * br * couplingfac
                    
                    if self.event_passes(p1lab): 
                        dbar1 = ctaus*p1lab.p/(mass*mN)
                        prob_decay1 = math.exp(-(self.distance)/dbar1)-math.exp(-(self.distance+self.length)/dbar1)
                        nsignals += weight_event * prob_decay1 * brN * br * couplingfac
                        
                    if self.event_passes(p2lab):
                        dbar2 = ctaus*p2lab.p/(mass*mN)
                        prob_decay2 = math.exp(-(self.distance)/dbar2)-math.exp(-(self.distance+self.length)/dbar2)
                        nsignals += weight_event * prob_decay2 * brN * br * couplingfac
                                       
                
        return nsignals, Us


    def get_events_interaction(self, mass, energy,
            modes=None,
            couplings = np.logspace(-8,-3,51),
            nsample=1,
            preselectioncuts="th<0.01 and p>100",
            coup_ref=1,
        ):

        # setup different couplings to scan over
        model = self.model
        if modes is None: modes = [key for key in model.production.keys()]
        nsignals, stat_p, stat_w = [], [], []
        for coupling in couplings:
            nsignals.append(0.)
            stat_p.append([])
            stat_w.append([])

        # loop over production modes
        for key in modes:

            GeV2_in_invmeter2 = (5e15)**2
            dirname = self.model.modelpath+"model/LLP_spectra/"
            filename=dirname+energy+"TeV_"+key+"_m_"+str(mass)+".npy"

            # try Load Flux file
            try:
                particles_llp,weights_llp=self.convert_list_to_momenta(
                    filename=filename, mass=mass,
                    filetype="npy", nsample=nsample, preselectioncut=preselectioncuts)
            except: continue

            # loop over particles, and record probablity to interact in volume
            for p,w in zip(particles_llp,weights_llp):
                # check if event passes
                if not self.event_passes(p): continue
                # weight of this event
                weight_event = w*self.luminosity*1000.
                # get sigmaints
                sigmaints = model.get_sigmaints(mass, couplings, p.e, self.ermin, self.ermax)

                #loop over couplings
                for icoup,coup in enumerate(couplings):
                    #add event weight
                    sigmaint = sigmaints[icoup]
                    lamdaint = 1. / self.numberdensity / sigmaint * GeV2_in_invmeter2
                    prob_int = self.length / lamdaint
                    couplingfac = model.get_production_scaling(key, mass, coup, coup_ref)
                    nsignals[icoup] += weight_event * couplingfac * prob_int
                    stat_p[icoup].append(p)
                    stat_w[icoup].append(weight_event * couplingfac * prob_int)

        return nsignals
    
    

    ###############################
    #  Export Results as HEPMC File
    ###############################

    def decay_llp(self, momentum, pids):
        
        # unspecified decays - can't do anything
        if pids==None:
            pids, momenta = None, []
        # not 2-body decays - not implemented yet
        elif len(pids)!=2:
            pids, momenta = None, []
        # 2=body decays
        else:
            m0 = momentum.m
            phi = random.uniform(-math.pi,math.pi)
            cos = random.uniform(-1.,1.)
            m1, m2 = self.masses(str(pids[0])), self.masses(str(pids[1]))
            p1, p2 = self.twobody_decay(momentum,m0,m1,m2,phi,cos)
            momenta = [p1,p2]
        return pids, momenta
    
    def write_hepmc_file(self, data, filename):
        
        # open file
        f= open(filename,"w")
        f.write("HepMC::Version 2.06.09\n")
        f.write("HepMC::IO_GenEvent-START_EVENT_LISTING\n")
        
        # loop over events
        for ievent, (weight, position, momentum, pids, finalstate) in enumerate(data):
            # Event Info
            # int: event number / int: number of multi paricle interactions [-1] / double: event scale [-1.] / double: alpha QCD [-1.] / double: alpha QED [-1.] / int: signal process id [0] / int: barcode for signal process vertex [-1] / int: number of vertices in this event [1] /  int: barcode for beam particle 1 [1] / int: barcode for beam particle 2 [0] /  int: number of entries in random state list (may be zero) [0] / long: optional list of random state integers [-] /  int: number of entries in weight list (may be zero) [0] / double: optional list of weights [-]
            f.write("E "+str(ievent)+" -1 -1. -1. -1. 0 -1 1 1 0 0 0\n")
            # int: number of entries in weight name list [0] /  std::string: list of weight names enclosed in quotes
            #f.write("N 1 \"Weight\" \n")
            # std::string: momentum units (MEV or GEV) [GeV] /  std::string: length units (MM or CM) [MM]
            f.write("U GEV MM\n")
            # double: cross section in pb /  double: error associated with this cross section in pb [0.]
            f.write("C "+str(weight)+" 0.\n")
            # PDF info - doesn't apply here
            f.write("F 0 0 0 0 0 0 0 0 0\n")
                
            #vertex
            npids= "0" if pids==None else str(len(pids))
            f.write("V -1 0 ")
            f.write(str(round(position.x*1000,10))+" ")
            f.write(str(round(position.y*1000,10))+" ")
            f.write(str(round(position.z*1000,10))+" ")
            f.write(str(round(position.t*1000,10))+" ")
            f.write("1 "+npids+" 0\n")
            
            # LLP
            status= "1" if pids==None else "2"
            f.write("P 1 32 ") # First particle, ID for Z'
            f.write(str(round(momentum.px,10))+" ")
            f.write(str(round(momentum.py,10))+" ")
            f.write(str(round(momentum.pz,10))+" ")
            f.write(str(round(momentum.e,10))+" ")
            f.write(str(round(momentum.m,10))+" ")
            f.write(status+ " 0 0 -1 0\n")

            #decay products
            if pids is None: continue
            for iparticle, (pid, particle) in enumerate(zip(pids, finalstate)):
                f.write("P "+str(iparticle+2)+" "+str(pid)+" ")
                f.write(str(round(particle.px,10))+" ")
                f.write(str(round(particle.py,10))+" ")
                f.write(str(round(particle.pz,10))+" ")
                f.write(str(round(particle.e,10))+" ")
                f.write(str(round(particle.m,10))+" ")
                f.write("1 0 0 0 0\n")
                
        # close file
        f.write("HepMC::IO_GenEvent-END_EVENT_LISTING\n")
        f.close()
        
    def write_csv_file(self, data, filename):
        
        # open file
        f= open(filename,"w")
        f.write("particle_id,particle_type,process,vx,vy,vz,vt,px,py,pz,m,q\n")
        
        # loop over events
        for ievent, (weight, position, momentum, pids, finalstate) in enumerate(data):
            
            #vertex
            vx, vy = round(position.x*1000,10), round(position.y*1000,10)
            vz, vt = round(position.z*1000,10), round(position.t*1000,10)
                        
            # LLP
            px, py = round(momentum.px,10), round(momentum.py,10)
            pz, m, q = round(momentum.pz,10), round(momentum.m ,10), 0
            particle_id, particle_type, process = ievent, 32, 0
            f.write(str(particle_id)+","+str(particle_type)+","+str(process)+",")
            f.write(str(vx)+","+str(vy)+","+str(vz)+","+str(vt)+",")
            f.write(str(px)+","+str(py)+","+str(pz)+","+str(m)+","+str(q)+"\n")
            
            #decay products
            if pids is None: continue
            for iparticle, (pid, particle) in enumerate(zip(pids, finalstate)):
                px, py = round(particle.px,10), round(particle.py,10)
                pz, m, q = round(particle.pz,10), round(particle.m ,10), self.charges(str(pid))
                particle_id, particle_type, process = ievent, pid, 0
                f.write(str(particle_id)+","+str(particle_type)+","+str(process)+",")
                f.write(str(vx)+","+str(vy)+","+str(vz)+","+str(vt)+",")
                f.write(str(px)+","+str(py)+","+str(pz)+","+str(m)+","+str(q)+"\n")
                
        # close file
        f.close()
        
           
    def write_events(self, mass, coupling, energy, filename=None, numberevent=10, zfront=0, nsample=1, seed=None, decaychannels=None, notime=True, t0=0, modes=None, return_data=False, extend_to_low_pt_scales={}, filetype="hepmc", preselectioncuts="th<0.01"):
        
        #set random seed
        random.seed(seed)
        
        # get weighted sample of LLPs
        _, _, _, weighted_raw_data, weights = self.get_events(mass=mass, energy=energy, couplings = [coupling], nsample=nsample, modes=modes, extend_to_low_pt_scales=extend_to_low_pt_scales, preselectioncuts=preselectioncuts)
        
        # unweight sample
        unweighted_raw_data = random.choices(weighted_raw_data[0], weights=weights[0], k=numberevent)
        eventweight = sum(weights[0])/float(numberevent)
        if decaychannels is not None:
            factor = sum([float(self.model.get_br(mode,mass,coupling)) for mode in decaychannels])
            eventweight = eventweight * factor
            # print (factor)
        
        # setup decay channels
        decaymodes = self.model.br_functions.keys()
        branchings = [float(self.model.get_br(mode,mass,coupling)) for mode in decaymodes]
        finalstates = [self.model.br_finalstate[mode] for mode in decaymodes]
        channels = [[[fs, mode], br] for mode, br, fs in zip(decaymodes, branchings, finalstates)]
        br_other = 1-sum(branchings)
        if br_other>0: channels.append([[None,"unspecified"], br_other])
        channels=np.array(channels).T
        
        # get LLP momenta and decay location
        unweighted_data = []
        for momentum in unweighted_raw_data:
            # determine choice of final state
            while True:
                pids, mode = random.choices(channels[0], weights=channels[1], k=1)[0]
                if (decaychannels is None) or (mode in decaychannels): break
            # position
            thetax, thetay = momentum.px/momentum.pz, momentum.py/momentum.pz
            posz = random.uniform(0,self.length)
            posx = thetax*self.distance
            posy = thetay*self.distance
            post = posz + t0
            if notime: position = LorentzVector(posx,posy,posz+zfront,0)
            else     : position = LorentzVector(posx,posy,posz+zfront,post)
            # decay
            pids, finalstate = self.decay_llp(momentum, pids)
            # save
            unweighted_data.append([eventweight, position, momentum, pids, finalstate])
        
        # prepare output filename
        dirname = self.model.modelpath+"model/events/"
        if not os.path.exists(dirname): os.mkdir(dirname)
        if filename==None: filename = dirname+str(mass)+"_"+str(coupling)+"."+filetype
        else: filename = self.model.modelpath + filename
          
        # write to file file
        if filetype=="hepmc": self.write_hepmc_file(filename=filename, data=unweighted_data)
        if filetype=="csv": self.write_csv_file(filename=filename, data=unweighted_data)
        
        #return
        if return_data: return weighted_raw_data[0], weights, unweighted_raw_data
        
    ###############################
    #  Plotting and other final processing
    ###############################

    def extract_contours(self,
            inputfile, outputfile,
            nevents=3, xlims=[0.01,1],ylims=[10**-6,10**-3],
        ):

        # load data
        masses,couplings,nsignals=np.load(inputfile, allow_pickle=True, encoding='latin1')
        m, c = np.meshgrid(masses, couplings)
        n = np.log10(np.array(nsignals).T+1e-20)

        # extract line
        cs = plt.contour (m,c,n, levels=[np.log10(nevents)])
        p = cs.collections[0].get_paths()[0]
        v = p.vertices
        xvals, yvals = v[:,0], v[:,1]
        plt.close()

        # save to fole
        f= open(outputfile,"w")
        for x, y in zip(xvals,yvals): f.write(str(x)+" "+str(y)+"\n")
        f.close()

    def plot_reach(self,
            setups,bounds,projections, bounds2=[],
            title=None, xlabel=r"Mass [GeV]", ylabel=r"Coupling",
            xlims=[0.01,1],ylims=[10**-6,10**-3], figsize=(7,5), legendloc=None,
            branchings=None, branchingsother=None,
            fs_label=14,
        ):

        # initiate figure
        matplotlib.rcParams.update({'font.size': 15})

        if branchings is None:
            fig, ax = plt.subplots(figsize=figsize)
        else:
            fig = plt.figure(figsize=figsize)
            spec = gridspec.GridSpec(nrows=2, width_ratios=[1],height_ratios=[1,0.3],wspace=0,hspace=0)
            ax = fig.add_subplot(spec[0])
        zorder=-100

        # Existing Constraints
        for bound in bounds2:
            filename, label, posx, posy, rotation = bound
            data=self.readfile(self.model.modelpath+"model/lines/"+filename)
            ax.fill(data.T[0], data.T[1], color="#efefef",zorder=zorder)
            ax.plot(data.T[0], data.T[1], color="darkgray"  ,zorder=zorder,lw=1)
            zorder+=1

        # Future sensitivities
        for projection in projections:
            filename, color, label, posx, posy, rotation = projection
            data=self.readfile(self.model.modelpath+"model/lines/"+filename)
            ax.plot(data.T[0], data.T[1], color=color, ls="dashed", zorder=zorder, lw=1)
            zorder+=1

        # Existing Constraints
        for bound in bounds:
            filename, label, posx, posy, rotation = bound
            data=self.readfile(self.model.modelpath+"model/lines/"+filename)
            ax.fill(data.T[0], data.T[1], color="gainsboro",zorder=zorder)
            ax.plot(data.T[0], data.T[1], color="dimgray"  ,zorder=zorder,lw=1)
            zorder+=1

        # labels
        for bound in bounds2:
            filename, label, posx, posy, rotation = bound
            if label is None: continue
            ax.text(posx, posy, label, fontsize=fs_label, color="darkgray", rotation=rotation)
        for projection in projections:
            filename, color, label, posx, posy, rotation = projection
            if label is None: continue
            ax.text(posx, posy, label, fontsize=fs_label, color=color, rotation=rotation)
        for bound in bounds:
            filename, label, posx, posy, rotation = bound
            if label is None: continue
            ax.text(posx, posy, label, fontsize=fs_label, color="dimgray", rotation=rotation)

        # forward experiment sensitivity
        for setup in setups:
            filename, label, color, ls, alpha, level = setup
            masses,couplings,nsignals=np.load(self.model.modelpath+"model/results/"+filename, allow_pickle=True, encoding='latin1')
            m, c = np.meshgrid(masses, couplings)
            n = np.log10(np.array(nsignals).T+1e-20)
            ax.contour (m,c,n, levels=[np.log10(level)]       ,colors=color,zorder=zorder, linestyles=ls)
            ax.contourf(m,c,n, levels=[np.log10(level),10**10],colors=color,zorder=zorder, alpha=alpha)
            ax.plot([0,0],[0,0], color=color,zorder=-1000, linestyle=ls, label=label)
            zorder+=1

        #frame
        ax.set_title(title)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(xlims[0],xlims[1])
        ax.set_ylim(ylims[0],ylims[1])
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        ax.legend(loc="upper right", bbox_to_anchor=legendloc, frameon=False, labelspacing=0)

        if branchings is not None:
            ax.tick_params(axis="x",direction="in", pad=-15)
            ax.set_xticklabels([])
            ax2 = fig.add_subplot(spec[1])
            for channel, color, ls, label, posx, posy in branchings:
                masses = np.logspace(np.log10(xlims[0]),np.log10(xlims[1]),1000)
                brvals = [self.model.get_br(channel, mass, 1) for mass in masses]
                ax2.plot(masses, brvals, color=color, ls=ls)
                ax2.text(posx, posy, label, fontsize=fs_label, color=color)
            if branchingsother is not None:
                color, ls, label, posx, posy, range = branchingsother
                masses = np.logspace(np.log10(range[0]),np.log10(range[1]),1000)
                brvals = [1-sum([self.model.get_br(branching[0], mass, 1) for branching in branchings])for mass in masses]
                ax2.plot(masses, brvals, color=color, ls=ls)
                ax2.text(posx, posy, label, fontsize=fs_label, color=color)
            ax2.set_xscale("log")
            ax2.set_yscale("log")
            ax2.set_xlim(xlims[0],xlims[1])
            ax2.set_ylim(0.01, 1.5)
            ax2.set_xlabel(xlabel)
            ax2.set_ylabel("BR")
            return plt, ax, ax2

        return plt

    def plot_production(self,
        masses, productions, condition="True", energy="14",
        xlims=[0.01,1],ylims=[10**-6,10**-3],
        xlabel=r"Mass [GeV]", ylabel=r"\sigma/\epsilon^2$ [pb]",
        figsize=(7,5), fs_label=14, title=None, legendloc=None, dolegend=True, ncol=1,
    ):

        # initiate figure
        matplotlib.rcParams.update({'font.size': 15})
        fig, ax = plt.subplots(figsize=figsize)

        # loop over production channels
        dirname = self.model.modelpath+"model/LLP_spectra/"
        for channels, massrange, color, label in productions:
            if massrange is None: massrange = xlims
            
            # loop over masses
            xvals, yvals = [], []
            
            # loop over channels
            if isinstance(channels, (list, tuple, np.ndarray))== False: channels=[channels]
            for mass in masses:
                if mass<massrange[0]: continue
                if mass>massrange[1]: continue
                total = 0
                for channel in channels:
                    filename = dirname+energy+"TeV_"+channel+"_m_"+str(mass)+".npy"
                    try:
                        data = np.load(filename)
                        for logth, logp, w in data.T:
                            if eval(condition): total+=w
                    except:
                        continue
                if total>0:
                    xvals.append(mass)
                    yvals.append(total+1e-10)

            # add to plot
            ax.plot(xvals, yvals, color=color, label=label)

        # finalize
        ax.set_title(title)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(xlims[0],xlims[1])
        ax.set_ylim(ylims[0],ylims[1])
        ax.set_xlabel(xlabel)
        ax.set_ylabel(ylabel)
        if dolegend: ax.legend(loc="upper right", bbox_to_anchor=legendloc, frameon=False, labelspacing=0, fontsize=fs_label, ncol=ncol)

        # return
        return plt
