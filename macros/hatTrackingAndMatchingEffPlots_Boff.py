#!/usr/bin/python
# -*- coding: iso-8859-15 -*-


from __future__ import print_function

import os,sys
from optparse import OptionParser

# Prevent ROOT from interpreting the command line arguments !
tmpargv = sys.argv
sys.argv = [ '-n' ]
import ROOT
ROOT.gErrorIgnoreLevel = ROOT.kWarning

from ROOT import TCanvas, TLegend
from ROOT import gROOT, gStyle
from ROOT import TH1F, TFile
sys.argv = tmpargv
from array import array
import ctypes
import numpy as np

def FixStyle():
    # ================ Fonts variable ================= #
    Font        = 132               # Times roman
    FontSize    = 0.05
    # ================ Title =================== #
    gStyle.SetTitleFont(Font)
    gStyle.SetTitleFont(Font, "X")
    gStyle.SetTitleFont(Font, "Y")
    gStyle.SetTitleFont(Font, "Z")
    gStyle.SetTitleFont(Font, "T")

    gStyle.SetTitleSize(FontSize   )
    gStyle.SetTitleSize(FontSize,"X")
    gStyle.SetTitleSize(FontSize,"Y")
    gStyle.SetTitleSize(FontSize,"Z")
    gStyle.SetTitleSize(FontSize,"T")

    gStyle.SetTitleX    ( 0.55      )   # Title box Y
    gStyle.SetTitleY    ( 1.00      )   # Title box Y
    
    # ================ Labels =================== #
    gStyle.SetLabelFont(Font)
    gStyle.SetLabelFont(Font, "X")
    gStyle.SetLabelFont(Font, "Y")
    gStyle.SetLabelFont(Font, "Z")
    gStyle.SetLabelFont(Font, "T")
    gStyle.SetLabelSize(FontSize)
    gStyle.SetLabelSize(FontSize,"X")
    gStyle.SetLabelSize(FontSize,"Y")
    gStyle.SetLabelSize(FontSize,"Z")
    gStyle.SetLabelSize(FontSize,"T")
    gStyle.SetPadTopMargin      ( 0.10      )
    gStyle.SetPadBottomMargin   ( 0.15      )


def GetEffHistMinMax(h):
    ymin = float("inf")
    ymax = float("-inf")

    for i in range(1, h.GetNbinsX() + 1):
        val = h.GetBinContent(i)
        err = h.GetBinError(i)

        if val == 0 and err == 0:
            continue  # skip empty bins

        ymin = min(ymin, val - err)
        ymax = max(ymax, val + err)

    return ymin, ymax

def plot_matching(self, inputs, hat, var, base):
    """
    Fast version: uses ROOT TTree::Draw instead of Python loops
    """


    if hat == 'that':
        otherhat = 'bhat'
    if hat == 'bhat':
        otherhat = 'that'
    
    if hat == 'that':
        variables = {
            "dx": (f"{hat} #DeltaX [mm]",
                f"seletrk_proj_{otherhat}{hat}_pos[0] - seletrk_{var}pos[0]",
                100, -50, 50),

            "dy": (f"{hat} #DeltaY [mm]",
                f"seletrk_proj_{otherhat}{hat}_pos[1] - seletrk_{var}pos[1]",
                100, -0.001, 0.001),

            "dz": (f"{hat} #DeltaZ [mm]",
                f"seletrk_proj_{otherhat}{hat}_pos[2] - seletrk_{var}pos[2]",
                200, -100, 100),

            "dr": (f"{hat} #DeltaR [mm]",
                f"sqrt(pow(seletrk_proj_{otherhat}{hat}_pos[0]-seletrk_{var}pos[0],2)"
                f"+pow(seletrk_proj_{otherhat}{hat}_pos[1]-seletrk_{var}pos[1],2)"
                f"+pow(seletrk_proj_{otherhat}{hat}_pos[2]-seletrk_{var}pos[2],2))",
                200, 0, 120),

            "dtheta": (f"{hat} #Delta#theta [deg]",
                    "acos("
                        "    TMath::Max(-1.0,"
                        "        TMath::Min(1.0,"
                        "        abs("
                        f"            (seletrk_proj_{otherhat}{hat}_dir[0]*seletrk_{var}dir[0] +"
                        f"            seletrk_proj_{otherhat}{hat}_dir[1]*seletrk_{var}dir[1] +"
                        f"            seletrk_proj_{otherhat}{hat}_dir[2]*seletrk_{var}dir[2]) /"
                        "            sqrt("
                        f"            (seletrk_proj_{otherhat}{hat}_dir[0]*seletrk_proj_{otherhat}{hat}_dir[0] +"
                        f"            seletrk_proj_{otherhat}{hat}_dir[1]*seletrk_proj_{otherhat}{hat}_dir[1] +"
                        f"            seletrk_proj_{otherhat}{hat}_dir[2]*seletrk_proj_{otherhat}{hat}_dir[2]) *"
                        f"            (seletrk_{var}dir[0]*seletrk_{var}dir[0] +"
                        f"            seletrk_{var}dir[1]*seletrk_{var}dir[1] +"
                        f"            seletrk_{var}dir[2]*seletrk_{var}dir[2])"
                        "            )"
                        "        )"
                        "        )"
                        "    )"
                        "    ) * 180/pi",
                    100, -45, 45),

            "dphi_xy": (f"{hat} #Delta#varphiXY [deg]",
                        f"(atan2(seletrk_{var}dir[0],(seletrk_{var}dir[1]))"
                        f"-atan2(-seletrk_proj_{otherhat}{hat}_dir[0],-(seletrk_proj_{otherhat}{hat}_dir[1])))*180/pi",
                        100, -45, 45),

            "dphi_yz": (f"{hat} #Delta#varphiYZ [deg]",
                        f"(atan2(seletrk_{var}dir[2],(seletrk_{var}dir[1]))"
                        f"-atan2(-seletrk_proj_{otherhat}{hat}_dir[2],-(seletrk_proj_{otherhat}{hat}_dir[1])))*180/pi",
                        100, -45, 45),
        }
    
    if hat == 'bhat':
        variables = {
            "dx": (f"{hat} #DeltaX [mm]",
                f"seletrk_proj_{otherhat}{hat}_pos[0] - seletrk_{var}pos[0]",
                100, -50, 50),

            "dy": (f"{hat} #DeltaY [mm]",
                f"seletrk_proj_{otherhat}{hat}_pos[1] - seletrk_{var}pos[1]",
                100, -0.001, 0.001),

            "dz": (f"{hat} #DeltaZ [mm]",
                f"seletrk_proj_{otherhat}{hat}_pos[2] - seletrk_{var}pos[2]",
                200, -100, 100),

            "dr": (f"{hat} #DeltaR [mm]",
                f"sqrt(pow(seletrk_proj_{otherhat}{hat}_pos[0]-seletrk_{var}pos[0],2)"
                f"+pow(seletrk_proj_{otherhat}{hat}_pos[1]-seletrk_{var}pos[1],2)"
                f"+pow(seletrk_proj_{otherhat}{hat}_pos[2]-seletrk_{var}pos[2],2))",
                200, 0, 120),

            "dtheta": (f"{hat} #Delta#theta [deg]",
                    "acos("
                        "    TMath::Max(-1.0,"
                        "        TMath::Min(1.0,"
                        "        abs("
                        f"            (seletrk_proj_{otherhat}{hat}_dir[0]*seletrk_{var}dir[0] +"
                        f"            seletrk_proj_{otherhat}{hat}_dir[1]*seletrk_{var}dir[1] +"
                        f"            seletrk_proj_{otherhat}{hat}_dir[2]*seletrk_{var}dir[2]) /"
                        f"            sqrt("
                        f"            (seletrk_proj_{otherhat}{hat}_dir[0]*seletrk_proj_{otherhat}{hat}_dir[0] +"
                        f"            seletrk_proj_{otherhat}{hat}_dir[1]*seletrk_proj_{otherhat}{hat}_dir[1] +"
                        f"            seletrk_proj_{otherhat}{hat}_dir[2]*seletrk_proj_{otherhat}{hat}_dir[2]) *"
                        f"            (seletrk_{var}dir[0]*seletrk_{var}dir[0] +"
                        f"            seletrk_{var}dir[1]*seletrk_{var}dir[1] +"
                        f"            seletrk_{var}dir[2]*seletrk_{var}dir[2])"
                        "            )"
                        "        )"
                        "        )"
                        "    )"
                        "    ) * 180/pi",
                    100, -45, 45),

            "dphi_xy": (f"{hat} #Delta#varphiXY [deg]",
                        f"(atan2(seletrk_{var}dir[0],(seletrk_{var}dir[1]))"
                        f"-atan2(seletrk_proj_{otherhat}{hat}_dir[0],(seletrk_proj_{otherhat}{hat}_dir[1])))*180/pi",
                        100, -45, 45),

            "dphi_yz": (f"{hat} #Delta#varphiYZ [deg]",
                        f"(atan2(seletrk_{var}dir[2],(seletrk_{var}dir[1]))"
                        f"-atan2(seletrk_proj_{otherhat}{hat}_dir[2],(seletrk_proj_{otherhat}{hat}_dir[1])))*180/pi",
                        100, -45, 45),
        }

    for key, (xlabel, expr_tpl, nb, xmin, xmax) in variables.items():

        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)

        histos = []
        leg = ROOT.TLegend(0.60, 0.88 - 0.04*len(inputs), 0.92, 0.88)
        leg.SetTextSize(0.025)

        for i, Input in enumerate(inputs):
            tree = Input.MultiAna.GetTree("ana")
            if not tree:
                continue

            if "MC_Boff" not in Input.Title:
                if hat == 'that':
                    momVar = "seletrk_bhat_inip"
                    MomentumConstraint = self.MomentumConstraint
                if hat == 'bhat':
                    momVar = "seletrk_that_inip"
                    MomentumConstraint = self.MomentumConstraint + 200

            if hat == 'that':
                cut = (
                f"{momVar} >= {MomentumConstraint}"
                f" && seletrk_nsfgseg == 1 && fabs(seletrk_bhat_pullmu) <1e6"
                f" && seletrk_proj_{otherhat}{hat}_inipos[0] != -999"
                f" && seletrk_proj_{otherhat}{hat}_finpos[0] != -999"
                f" && seletrk_proj_{otherhat}{hat}_pos[0] != -999"
                f" && seletrk_proj_{otherhat}{hat}_inipos[0] * seletrk_proj_{otherhat}{hat}_finpos[0] != 1e6"
                f" && (fabs(seletrk_proj_{otherhat}{hat}_inipos[1]-402.9600)<=0.1"
                f" || fabs(seletrk_proj_{otherhat}{hat}_inipos[1]+417.5000)<=0.1)"
                f" && sqrt(pow(seletrk_proj_{otherhat}{hat}_finpos[1]-seletrk_proj_{otherhat}{hat}_inipos[1],2)"
                f" + pow(seletrk_proj_{otherhat}{hat}_finpos[2]-seletrk_proj_{otherhat}{hat}_inipos[2],2)) >= 300"
                
                #f" && abs(seletrk_proj_{otherhat}{hat}_inipos[0])<900"
                #f" && seletrk_proj_{otherhat}{hat}_inipos[2]<-1200"
                #f" && seletrk_proj_{otherhat}{hat}_inipos[2]>-2700"
            ).format(hat=hat)
            
            elif hat == 'bhat':
            
                cut = (
                    f"{momVar} >= {MomentumConstraint}"
                    f" && seletrk_nsfgseg == 1 && fabs(seletrk_that_pullmu) <1e6"
                    f" && seletrk_proj_{otherhat}{hat}_inipos[0] != -999"
                    f" && seletrk_proj_{otherhat}{hat}_finpos[0] != -999"
                    f" && seletrk_proj_{otherhat}{hat}_pos[0] != -999"
                    f" && seletrk_proj_{otherhat}{hat}_inipos[0] * seletrk_proj_{otherhat}{hat}_finpos[0] != 1e6"
                    f" && (fabs(seletrk_proj_{otherhat}{hat}_inipos[1]-402.9600)<=0.1"
                    f" || fabs(seletrk_proj_{otherhat}{hat}_inipos[1]+417.5000)<=0.1)"
                    f" && sqrt(pow(seletrk_proj_{otherhat}{hat}_finpos[1]-seletrk_proj_{otherhat}{hat}_inipos[1],2)"
                    f" + pow(seletrk_proj_{otherhat}{hat}_finpos[2]-seletrk_proj_{otherhat}{hat}_inipos[2],2)) >= 300"
                    
                    #f" && abs(seletrk_proj_{otherhat}{hat}_inipos[0])<900"
                    #f" && seletrk_proj_{otherhat}{hat}_inipos[2]<-1200"
                    #f" && seletrk_proj_{otherhat}{hat}_inipos[2]>-2700"
                ).format(hat=hat)

            expr = expr_tpl.format(hat=hat, var=var)

            h = ROOT.TH1F(f"h_{Input.Title}_{key}", f";{xlabel};Entries", nb, xmin, xmax)
            h.SetLineColor(i+1)
            h.SetLineWidth(2)
            h.SetStats(0)

            tree.Draw(f"{expr} >> {h.GetName()}", cut, "goff")

            if h.Integral() > 0:
                h.Scale(1./h.Integral())

            mean = h.GetMean()
            rms  = h.GetRMS()

            histos.append(h)
            leg.AddEntry(h, f"{Input.Title} (#mu={mean:.3f}, #sigma={rms:.3f})", "l")

        if not histos:
            continue

        ymax = max(h.GetMaximum() for h in histos)
        for i, h in enumerate(histos):
            h.SetMaximum(1.2*ymax)
            h.Draw("HIST" if i == 0 else "HIST SAME")

        self.Canv.SetGrid()
        leg.Draw()
        self.PrintPDF(base, f"{hat}_{key}")


def BuildProgressiveCuts(self, momVar, HAT, OTHERHAT, MomentumConstraint, isMCBoff):
    namecuts = []

    baseCuts = []

    baseCuts.append(f"{momVar} >= {MomentumConstraint} && 6000 >= {momVar}")
    namecuts.append("High Momentum ")
    baseCuts.append("seletrk_nsfgseg == 1")
    namecuts.append("SFGseg unicity ")
    baseCuts.append(f"fabs(seletrk_{OTHERHAT}_pullmu) <1e6")
    namecuts.append("OtherHAT PID (off) ")

    baseCuts.append(f"seletrk_proj_{OTHERHAT}{HAT}_inipos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != -999")
    namecuts.append("Successful projection ")

    baseCuts.append(
        f"(sqrt(pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[1]-seletrk_proj_{OTHERHAT}{HAT}_inipos[1],2)"
        f"+pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[2]-seletrk_proj_{OTHERHAT}{HAT}_inipos[2],2)) >= 300)"
    )
    namecuts.append("Long projection ")

    baseCuts.append(
        f"(seletrk_proj_{OTHERHAT}{HAT}_inipos[0] * seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != 1e6)"
    )
    namecuts.append("Endplate conservation ")

    baseCuts.append(
        f"(fabs(seletrk_proj_{OTHERHAT}{HAT}_inipos[1]-402.9600)<=0.1 || "
        f"fabs(seletrk_proj_{OTHERHAT}{HAT}_inipos[1]--398.4600)<=0.1)"
    )
    namecuts.append("HAT entrance y ")

    baseCuts.append(
        f"(seletrk_{HAT}_inip != -999)"
    )
    namecuts.append("HAT object existence ")

    return baseCuts, namecuts




class MultiAnaHandler:
    """
    Class to carry around the MultiAnalysisTools and its title
    
    """
    def __init__(self, Title, File):
        self.File = File
        self.Title = Title
        self.MultiAna = ROOT.DataSample(File)
        self.MultiAna.SetCurrentTree("default")
        if self.MultiAna.HasTree("ana"):
            self.MultiAna.SetCurrentTree("ana")

class VarPlotHandler:
    """
    Class to carry around the information needed to plot a specific quantity
    
    """
    def __init__(self, Var, Title, Page, BinDef, LegPos):
        self.Var = Var
        self.Title = Title
        self.Page = Page
        self.BinDef = BinDef
        self.LegPos = LegPos

class HatTrackingAndMatchingEfficiency:
    """
    Class to plot the results of hatTrackingAndMatchingEffSystematics
    
    """
    def __init__(self, options, inputStr):
        """
        Instantiate the requested custom generator class.
        """
        self.OutputName = options.out
        self.PageMode = options.pagemode
        self.PngMode = options.pngmode
        self.MomentumConstraint = options.MomentumConstraint

        self.pagecntr = 0

        self.Input = []
        for S,inStr in enumerate(inputStr):
            if inStr.find(':') != -1:
                [T,F] = inStr.split(':',1)
            else:
                F = inStr
                T = "File"+str(S)
            self.Input.append(MultiAnaHandler(T,F))

        self.Draw = ROOT.DrawingTools(self.Input[0].File)
        self.Draw.SetLegendPos(0.6, 0.5)
        self.Canv = ROOT.TCanvas()

    # ============ PDF stuff ==============
    def OpenPDF(self, base):
        self.pagecntr = 1
        if not self.PageMode:
            self.Canv.Print(base+'.pdf[')

    def PrintPDF(self, base, pageName=''):
        if not self.PageMode:
            filename = base+'.pdf'
        else:
            if self.PngMode:
                extension = '.png'
            else:
                extension = '.pdf'
            if not pageName == "":
                filename = base+'_'+pageName+extension
            else:
                filename = base+'_page'+str(self.pagecntr)+extension
        self.Canv.Print(filename)
        self.Canv.Clear()
        self.Canv.SetGrid()
        self.pagecntr = self.pagecntr + 1

    def ClosePDF(self, base):
        self.pagecntr = -1
        if not self.PageMode:
            self.Canv.Print(base+'.pdf]')
        self.Canv.Clear()



   # =====================================
    def Make_ROOTfile(self, Options = ""):

        print('\n\n\nMake ROOT\n\n\n')
        MomentumConstraint = self.MomentumConstraint

        HATVars = [["that", "that_fin"],["bhat", "bhat_ini"]]

        outdir = f"{self.OutputName}/ROOT"
        print(outdir)
        
        ###################################
        
        for I,Input in enumerate(self.Input):

            tree = Input.MultiAna.GetTree("ana")

            
            os.makedirs(outdir, exist_ok=True)

            outfile = ROOT.TFile(
                f"{outdir}/{Input.Title}_Eff_populations.root",
                "RECREATE"
            )

            for t,HATName in enumerate(HATVars):
                
                HAT = HATName[0]
                OTHERHAT = HATVars[t-1][0]
                VAR = HATName[1]
                
                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVar = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVar = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVar = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVar = "truetrk_crossing_that_inip"
                
                if "MC_Boff" not in Input.Title:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                else:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                extraCutNum = extraCutDenom + "&&"  + (
                    '(seletrk_' + HAT + '_inip != -999)'
                )
                


                # Denominator tree
                tree_denom = tree.CopyTree(extraCutDenom)
                tree_denom.SetName(f"{HAT}_Denominator")
                tree_denom.SetTitle(f"{Input.Title} {HAT} denominator")

                # Numerator tree
                tree_num = tree.CopyTree(extraCutNum)
                tree_num.SetName(f"{HAT}_Numerator")
                tree_num.SetTitle(f"{Input.Title} {HAT} numerator")

            outfile.Write()
            outfile.Close()
                        



    def Plot_Matchings(self):
        print("\n>>> Overlay matching delta plots")
        base = self.OutputName + "_Matching"
        self.OpenPDF(base)
        plot_matching(self,self.Input, "that", "that_fin", base)
        plot_matching(self,self.Input, "bhat", "bhat_ini", base)
        self.ClosePDF(base)


    # =====================================
    def Plot_EffiVsMomentum(self, Options = ""):
        
        
        print('\n\n\nEffiVsMomentum\n\n\n')
        OptList = Options.split(',')
        # Open the pdf file
        OutputName = self.OutputName + '_EffiVsMomentum'
        MomentumConstraint = self.MomentumConstraint
        if "SameSide" in OptList:
            OutputName = OutputName + '_SameSide'
        self.OpenPDF(OutputName)

        HATVars = [["that", "that"],["bhat", "bhat"]]


        ###################################
        for b,Bin in enumerate([10,1]):
            self.Canv.Clear()
            self.Canv.SetGrid()
            MinY = 0.5
            if b == 1:
                self.Canv.Divide(2,2)
                MinY = 0.5
            for t,HATName in enumerate(HATVars):
                if b == 1:
                    self.Canv.cd(t+1)
                for I,Input in enumerate(self.Input):
                    
                    
                    # First plot
                    # Special treatment for first plot
                    if not I:
                        Superpose = ""
                    else:
                        Superpose = "same"
                    HAT = HATName[0]
                    OTHERHAT = HATVars[t-1][0]
                    VAR = HATName[1]

                    if "MC_Boff" not in Input.Title:
                        if HAT == 'that':
                            momVar = "seletrk_bhat_inip"
                            MomentumConstraint = self.MomentumConstraint
                        if HAT == 'bhat':
                            momVar = "seletrk_that_inip"
                            MomentumConstraint = self.MomentumConstraint + 200
                    else:
                        if HAT == 'that':
                            momVar = "truetrk_crossing_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "truetrk_crossing_that_inip"
                            
                    # ==============================
                    # Variable
                    # ==============================
                    if HAT == 'that':
                        var = "seletrk_that_inip"
                    if HAT == 'bhat':
                        var = "seletrk_bhat_inip"

                    if "MC_Boff" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                    #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inip != -999'
                        
                        ')'
                    )

                    self.Draw.DrawEff(self.Input[I].MultiAna, var,Bin, MomentumConstraint, 6000, extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +f" efficiency;{HAT} entry Momentum [MeV/c]")
                        HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.95,1.002)
                    if b == 1:
                        Effi = "Efficiency"
                        if "SameSide" in OptList:
                            Effi = Effi+" SameSide"
                        RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                        Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                        x = ctypes.c_double(0)
                        y = ctypes.c_double(0)
                        Plot.GetPoint(0, x, y)
                        yLow = Plot.GetErrorYlow(0)
                        yHigh = Plot.GetErrorYhigh(0)
                        Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                        print(RetText+" = "+Results)
                        
                        tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                        print("\n\nTree:", tree)
                        print("Total:", tree.GetEntries())        
                        print("Denominator:", tree.GetEntries(extraCutDenom))
                        print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                if b == 0:
                    self.PrintPDF(OutputName, HAT+'EffiVsMom')

        
                if b == 1:
                    self.PrintPDF(OutputName, HAT+'EffiVsMom')
                    
                 
        for b,Bin in enumerate([25,1]):  
            self.Canv.Clear()
            self.Canv.SetGrid()
            MinY = 0.5
            if b == 1:
                self.Canv.Divide(2,2)
                MinY = 0.5       
            for t,HATName in enumerate(HATVars):
                if b == 1:
                    self.Canv.cd(t+1)
                for I,Input in enumerate(self.Input):
                    
                    
                    # First plot
                    # Special treatment for first plot
                    if not I:
                        Superpose = ""
                    else:
                        Superpose = "same"
                    HAT = HATName[0]
                    OTHERHAT = HATVars[t-1][0]
                    VAR = HATName[1]

                    if "MC_Boff" not in Input.Title:
                        if HAT == 'that':
                            momVar = "seletrk_bhat_inip"
                            MomentumConstraint = self.MomentumConstraint
                        if HAT == 'bhat':
                            momVar = "seletrk_that_inip"
                            MomentumConstraint = self.MomentumConstraint + 200
                    else:
                        if HAT == 'that':
                            momVar = "truetrk_crossing_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "truetrk_crossing_that_inip"

                    if "MC_Boff" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                    #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inip != -999'
                        
                        ')'
                    )
                    
                    if HAT == 'that':
                        var = "seletrk_that_inip"
                    if HAT == 'bhat':
                        var = "seletrk_bhat_inip"

                    self.Draw.DrawEff(self.Input[I].MultiAna, var,Bin, MomentumConstraint, 6000, extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +" efficiency;" + HAT + "entry Momentum at x>0 [MeV/c]")
                        HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.5,1.002)
                    if b == 1:
                        Effi = "Efficiency"
                        if "SameSide" in OptList:
                            Effi = Effi+" SameSide"
                        RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                        Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                        x = ctypes.c_double(0)
                        y = ctypes.c_double(0)
                        Plot.GetPoint(0, x, y)
                        yLow = Plot.GetErrorYlow(0)
                        yHigh = Plot.GetErrorYhigh(0)
                        Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                        print(RetText+" = "+Results)
                        
                        tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                        print("\n\nTree:", tree)
                        print("Total:", tree.GetEntries())        
                        print("Denominator:", tree.GetEntries(extraCutDenom))
                        print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')
                        
                if b == 0:
                    self.PrintPDF(OutputName, HAT+'EffiVsMom')

        
                if b == 1:
                    self.PrintPDF(OutputName, HAT+'EffiVsMom')
                    
                                
                    
        for b,Bin in enumerate([25,1]):    
            self.Canv.Clear()
            self.Canv.SetGrid()
            MinY = 0.5
            if b == 1:
                self.Canv.Divide(2,2)
                MinY = 0.5     
            for t,HATName in enumerate(HATVars):
                if b == 1:
                    self.Canv.cd(t+1)
                for I,Input in enumerate(self.Input):
                    
                    
                    # First plot
                    # Special treatment for first plot
                    if not I:
                        Superpose = ""
                    else:
                        Superpose = "same"
                    HAT = HATName[0]
                    OTHERHAT = HATVars[t-1][0]
                    VAR = HATName[1]

                    if "MC_Boff" not in Input.Title:
                        if HAT == 'that':
                            momVar = "seletrk_bhat_inip"
                            MomentumConstraint = self.MomentumConstraint
                        if HAT == 'bhat':
                            momVar = "seletrk_that_inip"
                            MomentumConstraint = self.MomentumConstraint + 200
                    else:
                        if HAT == 'that':
                            momVar = "truetrk_crossing_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "truetrk_crossing_that_inip"

                    if "MC_Boff" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                    #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inip != -999'
                        
                        ')'
                    )
                    
                    if HAT == 'that':
                        var = "seletrk_that_inip"
                    if HAT == 'bhat':
                        var = "seletrk_bhat_inip"

                    self.Draw.DrawEff(self.Input[I].MultiAna, var,Bin, MomentumConstraint, 6000, extraCutNum + " && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] < 0",extraCutDenom + " && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] < 0",Superpose,'PUR',self.Input[I].Title)

                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +" efficiency;" + HAT + "entry Momentum at x<0 [MeV/c]")
                        HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.5,1.002)
                    if b == 1:
                        Effi = "Efficiency"
                        if "SameSide" in OptList:
                            Effi = Effi+" SameSide"
                        RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                        Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                        x = ctypes.c_double(0)
                        y = ctypes.c_double(0)
                        Plot.GetPoint(0, x, y)
                        yLow = Plot.GetErrorYlow(0)
                        yHigh = Plot.GetErrorYhigh(0)
                        Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                        print(RetText+" = "+Results)
                        
                        tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                        print("\n\nTree:", tree)
                        print("Total:", tree.GetEntries())        
                        print("Denominator:", tree.GetEntries(extraCutDenom))
                        print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                if b == 0:
                    self.PrintPDF(OutputName, HAT+'EffiVsMom')

        
                if b == 1:
                    self.PrintPDF(OutputName, HAT+'EffiVsMom')

        self.ClosePDF(OutputName)



    # =====================================
    def Plot_EffiVsPosition(self, Options = ""):
        
        print('\n\n\nEffiVsPosition\n\n\n')
        OptList = Options.split(',')
        # Open the pdf file
        OutputName = self.OutputName + '_EffiVsPosition'
        MomentumConstraint = self.MomentumConstraint
        if "SameSide" in OptList:
            OutputName = OutputName + '_SameSide'
        self.OpenPDF(OutputName)

        HATVars = [["that", "that"],["bhat", "bhat"]]
        
        minpos = [-1000, -1200, -3000]
        maxpos = [1000, 1200, -1000]


        ###################################
        for b,Bin in enumerate([25,1]):
            self.Canv.Clear()
            self.Canv.SetGrid()
            MinY = 0.5
            if b == 1:
                self.Canv.Divide(2,2)
                MinY = 0.5
            for t,HATName in enumerate(HATVars):
                
                for index,pos in enumerate(['X','Y','Z']):
                
                    if b == 1:
                        self.Canv.cd(t+1)
                    for I,Input in enumerate(self.Input):
                        
                        
                        # First plot
                        # Special treatment for first plot
                        if not I:
                            Superpose = ""
                        else:
                            Superpose = "same"
                        HAT = HATName[0]
                        OTHERHAT = HATVars[t-1][0]
                        VAR = HATName[1]

                        if "MC_Boff" not in Input.Title:
                            if HAT == 'that':
                                momVar = "seletrk_bhat_inip"
                                MomentumConstraint = self.MomentumConstraint
                            if HAT == 'bhat':
                                momVar = "seletrk_that_inip"
                                MomentumConstraint = self.MomentumConstraint + 200
                        else:
                            if HAT == 'that':
                                momVar = "truetrk_crossing_bhat_inip"
                            if HAT == 'bhat':
                                momVar = "truetrk_crossing_that_inip"

                        if "MC_Boff" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                        #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inip != -999'
                            
                            ')'
                        )
                        
                        
                        
                        
                        if Bin == 25 and index == 0 and HAT == 'bhat':
                            bin_idx = 15

                            binWidth = (maxpos[index] - minpos[index])/Bin
                            xlow  = minpos[index] + (bin_idx - 1)*binWidth
                            xhigh = minpos[index] + bin_idx*binWidth

                            xvar = f"seletrk_proj_thatbhat_inipos[{index}]"
                            binCut = f"({xvar} >= {xlow} && {xvar} < {xhigh})"

                            denomBinCut = f"({extraCutDenom} && {binCut})"
                            numBinCut   = f"({extraCutNum} && {binCut})"

                            tree = self.Input[I].MultiAna.GetTree("ana")

                            print('File: ', self.Input[I].Title, ' in bin ', bin_idx, f' (seletrk_proj_thatbhat_inipos[{index}] spanning {xlow} -> {xhigh})',flush=True)
                            print('In denominator:',flush = True)
                            tree.Scan("run:subrun:evt", denomBinCut)
                            print('In numerator (creates efficiency):',flush = True)
                            tree.Scan("run:subrun:evt", numBinCut)
                            print('In denominator but not numerator (creates inefficiency):',flush = True)                            
                            tree.Scan("run:subrun:evt", f"{denomBinCut} && !({numBinCut})")


                        self.Draw.DrawEff(self.Input[I].MultiAna, 'seletrk_proj_' + OTHERHAT + VAR + f"_inipos[{index}]",Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        
                        if not I:
                            HATvsMomEffi = self.Draw.GetLastGraph()
                            FixStyle()
                            HATvsMomEffi.SetTitle(HAT +" efficiency;" + VAR + f" projection entry {pos} [mm]")
                            HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.5,1.002)
                        if b == 1:
                            Effi = "Efficiency"
                            if "SameSide" in OptList:
                                Effi = Effi+" SameSide"
                            RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                            Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                            x = ctypes.c_double(0)
                            y = ctypes.c_double(0)
                            Plot.GetPoint(0, x, y)
                            yLow = Plot.GetErrorYlow(0)
                            yHigh = Plot.GetErrorYhigh(0)
                            Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                            print(RetText+" = "+Results)
                            
                            tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                            print("\n\nTree:", tree)
                            print("Total:", tree.GetEntries())        
                            print("Denominator:", tree.GetEntries(extraCutDenom))
                            print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                    if b == 0:
                        self.PrintPDF(OutputName, HAT+f"EffiVsPos{pos}")
                        
                    if b == 1:
                        self.PrintPDF(OutputName, HAT+f"EffiVsPos{pos}")
                        
                
                for index,pos in enumerate(['X','Y','Z']):
                
                    if b == 1:
                        self.Canv.cd(t+1)
                    for I,Input in enumerate(self.Input):
                        
                        
                        # First plot
                        # Special treatment for first plot
                        if not I:
                            Superpose = ""
                        else:
                            Superpose = "same"
                        HAT = HATName[0]
                        OTHERHAT = HATVars[t-1][0]
                        VAR = HATName[1]

                        if "MC_Boff" not in Input.Title:
                            if HAT == 'that':
                                momVar = "seletrk_bhat_inip"
                                MomentumConstraint = self.MomentumConstraint
                            if HAT == 'bhat':
                                momVar = "seletrk_that_inip"
                                MomentumConstraint = self.MomentumConstraint + 200
                        else:
                            if HAT == 'that':
                                momVar = "truetrk_crossing_bhat_inip"
                            if HAT == 'bhat':
                                momVar = "truetrk_crossing_that_inip"

                        if "MC_Boff" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                        #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inip != -999'
                            
                            ')'
                        )
                        
                        




                        if HAT == 'that':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_that_finpos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        if HAT == 'bhat':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_bhat_inipos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        
                        if not I:
                            HATvsMomEffi = self.Draw.GetLastGraph()
                            FixStyle()
                            HATvsMomEffi.SetTitle(HAT +" efficiency;" + HAT + f" / {HAT} actual {pos} [mm]")
                            HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.5,1.002)
                        if b == 1:
                            Effi = "Efficiency"
                            if "SameSide" in OptList:
                                Effi = Effi+" SameSide"
                            RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                            Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                            x = ctypes.c_double(0)
                            y = ctypes.c_double(0)
                            Plot.GetPoint(0, x, y)
                            yLow = Plot.GetErrorYlow(0)
                            yHigh = Plot.GetErrorYhigh(0)
                            Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                            print(RetText+" = "+Results)
                            
                            tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                            print("\n\nTree:", tree)
                            print("Total:", tree.GetEntries())        
                            print("Denominator:", tree.GetEntries(extraCutDenom))
                            print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                    if b == 0:
                        self.PrintPDF(OutputName, HAT+f"EffiVsPos{pos}")
                        
                    if b == 1:
                        self.PrintPDF(OutputName, HAT+f"EffiVsPos{pos}")
                
                
                for index,pos in enumerate(['X','Y','Z']):
                
                    if b == 1:
                        self.Canv.cd(t+1)
                    for I,Input in enumerate(self.Input):
                        
                        
                        # First plot
                        # Special treatment for first plot
                        if not I:
                            Superpose = ""
                        else:
                            Superpose = "same"
                        HAT = HATName[0]
                        OTHERHAT = HATVars[t-1][0]
                        VAR = HATName[1]

                        if "MC_Boff" not in Input.Title:
                            if HAT == 'that':
                                momVar = "seletrk_bhat_inip"
                                MomentumConstraint = self.MomentumConstraint
                            if HAT == 'bhat':
                                momVar = "seletrk_that_inip"
                                MomentumConstraint = self.MomentumConstraint + 200
                        else:
                            if HAT == 'that':
                                momVar = "truetrk_crossing_bhat_inip"
                            if HAT == 'bhat':
                                momVar = "truetrk_crossing_that_inip"

                        if "MC_Boff" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                        #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inip != -999'
                            
                            ')'
                        )


                        if HAT == 'that':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_sfg_inipos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        if HAT == 'bhat':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_sfg_finpos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        
                        if not I:
                            HATvsMomEffi = self.Draw.GetLastGraph()
                            FixStyle()
                            HATvsMomEffi.SetTitle(HAT +" efficiency;" + HAT + f" / SFG projection origin {pos} [mm]")
                            HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.5,1.002)
                        if b == 1:
                            Effi = "Efficiency"
                            if "SameSide" in OptList:
                                Effi = Effi+" SameSide"
                            RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                            Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                            x = ctypes.c_double(0)
                            y = ctypes.c_double(0)
                            Plot.GetPoint(0, x, y)
                            yLow = Plot.GetErrorYlow(0)
                            yHigh = Plot.GetErrorYhigh(0)
                            Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                            print(RetText+" = "+Results)
                            
                            tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                            print("\n\nTree:", tree)
                            print("Total:", tree.GetEntries())        
                            print("Denominator:", tree.GetEntries(extraCutDenom))
                            print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                    if b == 0:
                        self.PrintPDF(OutputName, HAT+f"EffiVsPos{pos}")
                        
                    if b == 1:
                        self.PrintPDF(OutputName, HAT+f"EffiVsPos{pos}")

        self.ClosePDF(OutputName)





    def Plot_EffiVsPositionProg(self, Options=""):

        print("\n\n\nEffiVsPositionProg\n\n\n")
        OptList = Options.split(',')

        OutputName = self.OutputName + "_EffiVsPositionProg"
        self.OpenPDF(OutputName)

        HATVars = [["that", "that"], ["bhat", "bhat"]]
        minpos = [-1000, -1200, -3000]
        maxpos = [1000, 1200, -1000]

        for t, HATName in enumerate(HATVars):
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]


            momVar = "seletrk_bhat_inip" if HAT == "that" else "seletrk_that_inip"
            # atomic cuts
            if HAT == 'that':
                CutList, namecuts = BuildProgressiveCuts(self,
                        momVar, HAT, OTHERHAT, self.MomentumConstraint,
                        False
                    )
            if HAT == 'bhat':
                CutList, namecuts = BuildProgressiveCuts(self,
                        momVar, HAT, OTHERHAT, self.MomentumConstraint+200,
                        False
                    )
            
            for index, pos in enumerate(['X', 'Y', 'Z']):

                                

                # progressive loop
                for icut in range(len(CutList)):
                    self.Canv.Clear()
                    self.Canv.SetGrid()
                    
                    """

                    # momentum variable
                    if "MC_Boff" not in Input.Title:
                        momVar = "seletrk_bhat_inip" if HAT == "that" else "seletrk_that_inip"
                    else:
                        momVar = "truetrk_crossing_bhat_inip" if HAT == "that" else "truetrk_crossing_that_inip"
                    """

                    for I, Input in enumerate(self.Input):
                    
                        


                        Superpose = "" if not I else "same"

                        if icut == 0:
                            denom = "1"
                            num   = "(" + CutList[0] + ")"
                        else:
                            denom = "( 1 && " + " && ".join(CutList[:icut]) + ")"
                            num   = "( 1 && " + " && ".join(CutList[:icut+1]) + ")"


                        self.Draw.DrawEff(
                            Input.MultiAna,
                            f"seletrk_proj_{OTHERHAT}{VAR}_inipos[{index}]",
                            50,
                            minpos[index],
                            maxpos[index],
                            num,
                            denom,
                            Superpose,
                            "PUR",
                            f"{Input.Title}"
                        )

                        # print diagnostics
                        tree = Input.MultiAna.GetTree("ana")
                        
                        if icut == 0:
                            print()
                        else:
                            print(
                                f"{Input.Title} | {HAT} | {pos} | " + " + ".join(namecuts[:icut+1]) + ";"
                                f"Den={tree.GetEntries(denom)} "
                                f"Num={tree.GetEntries(num)}"
                            )
                            
                        if not I:
                            g = self.Draw.GetLastGraph()
                            FixStyle()
                            g.SetTitle(
                                f"{HAT} Cumulative cut efficiency vs {pos} \n" + " + ".join(namecuts[:icut+1]) + ";"
                                f"{VAR} projection entry {pos} [mm]"
                            )
                            g.GetHistogram().GetYaxis().SetRangeUser(0.0, 1.002)


                    self.PrintPDF(OutputName, f"{HAT}_Cum_EffiVsPos{pos}_Prog_cut{icut:02d}")
                            
                        
                # progressive loop
                for icut in range(len(CutList)):
                    self.Canv.Clear()
                    self.Canv.SetGrid()
                    
                    """

                    # momentum variable
                    if "MC_Boff" not in Input.Title:
                        momVar = "seletrk_bhat_inip" if HAT == "that" else "seletrk_that_inip"
                    else:
                        momVar = "truetrk_crossing_bhat_inip" if HAT == "that" else "truetrk_crossing_that_inip"
                    """

                    for I, Input in enumerate(self.Input):
                    
                        


                        Superpose = "" if not I else "same"

                        denom = "1"
                        num   = "(" + CutList[icut] + ")"



                        self.Draw.DrawEff(
                            Input.MultiAna,
                            f"seletrk_proj_{OTHERHAT}{VAR}_inipos[{index}]",
                            50,
                            minpos[index],
                            maxpos[index],
                            num,
                            denom,
                            Superpose,
                            "PUR",
                            f"{Input.Title}"
                        )

                        # print diagnostics
                        tree = Input.MultiAna.GetTree("ana")
                        
                        if icut == 0:
                            print()
                        else:
                            print(
                                f"{Input.Title} | {HAT} | {pos} | {namecuts[icut]};"
                                f"Den={tree.GetEntries(denom)} "
                                f"Num={tree.GetEntries(num)}"
                            )

                        if not I:
                            g = self.Draw.GetLastGraph()
                            FixStyle()
                            g.SetTitle(
                                f"{HAT} Individual cut efficiency vs {pos} \n + {namecuts[icut]};"
                                f"{VAR} projection entry {pos} [mm]"
                            )
                            g.GetHistogram().GetYaxis().SetRangeUser(0.0, 1.002)


                    self.PrintPDF(OutputName, f"{HAT}_Indiv_EffiVsPos{pos}_Prog_cut{icut:02d}")






        self.ClosePDF(OutputName)






    def Plot_histosVsPositionProg(self, Options=""):

        print("\n\n\nhistosVsPositionProg\n\n\n")
        OptList = Options.split(',')

        OutputName = self.OutputName + "_histosVsPositionProg"
        self.OpenPDF(OutputName)

        HATVars = [["that", "that"], ["bhat", "bhat"]]
        minpos = [-1000, -1200, -3000]
        maxpos = [1000, 1200, -1000]

        for t, HATName in enumerate(HATVars):
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]


            momVar = "seletrk_bhat_inip" if HAT == "that" else "seletrk_that_inip"
            # atomic cuts
            if HAT == 'that':
                CutList, namecuts = BuildProgressiveCuts(self,
                        momVar, HAT, OTHERHAT, self.MomentumConstraint,
                        False
                    )
            if HAT == 'bhat':
                CutList, namecuts = BuildProgressiveCuts(self,
                        momVar, HAT, OTHERHAT, self.MomentumConstraint+200,
                        False
                    )
                
                
                
            
            
            for index, pos in enumerate(['X', 'Y', 'Z']):

                                

                # progressive loop
                for I, Input in enumerate(self.Input):

                    
                    tree = Input.MultiAna.GetTree("ana")
                    Superpose = "" if not I else "same"

                    
                    """

                    # momentum variable
                    if "MC_Boff" not in Input.Title:
                        momVar = "seletrk_bhat_inip" if HAT == "that" else "seletrk_that_inip"
                    else:
                        momVar = "truetrk_crossing_bhat_inip" if HAT == "that" else "truetrk_crossing_that_inip"
                    """

                    for icut in range(len(CutList)):
                        self.Canv.Clear()
                        self.Canv.SetGrid() 
                    
                        var = (
                        f"seletrk_proj_{OTHERHAT}{HAT}_inipos[{index}]"
                        )



                        if icut == 0:
                            denom = "1"
                            num   = "(" + CutList[0] + ")"
                        else:
                            denom = "( 1 && " + " && ".join(CutList[:icut]) + ")"
                            num   = "( 1 && " + " && ".join(CutList[:icut+1]) + ")"
                            


                        # ==============================
                        # Histograms
                        # ==============================
                        hDen = ROOT.TH1F(
                            f"hDen_{Input.Title}_{HAT}_{I}",
                            "",
                            25, minpos[index], maxpos[index]
                        )

                        hNum = ROOT.TH1F(
                            f"hNum_{Input.Title}_{HAT}_{I}",
                            "",
                            25, minpos[index], maxpos[index]
                        )

                        hDen.Sumw2()
                        hNum.Sumw2()
                        

                        tree.Project(hDen.GetName(), var, denom)
                        tree.Project(hNum.GetName(), var, num)

                        # ==============================
                        # Style
                        # ==============================
                        hDen.SetLineColor(ROOT.kGray+2)
                        hDen.SetFillColor(ROOT.kGray)
                        hDen.SetFillStyle(1001)
                        hDen.SetLineWidth(1)
                        hDen.SetStats(0)
                        hNum.SetStats(0)
                        

                        hNum.SetLineColor(ROOT.kRed)
                        hNum.SetLineWidth(2)
                        hNum.SetFillStyle(0)   # no fill (step only)


                        hDen.SetTitle(
                            f"{HAT} {Input.Title}  \n" + " + ".join(namecuts[:icut+1]) + ";"
                            f"{HAT} Projection entrance {pos} [mm];Entries"
                        )
                        
                        hDen.Draw("HIST")
                        hNum.Draw("HIST SAME")

                        
                        
                        leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                        
                        leg.SetTextSize(0.03)

                        leg.AddEntry(hDen, "Denominator population", "f")
                        leg.AddEntry(hNum, "Numerator population", "l")

                        leg.Draw()  


                        self.PrintPDF(OutputName, f"{HAT}_Cum_histosVsPos{pos}_Prog_cut{icut:02d}")
                            


            for index, pos in enumerate(['X', 'Y', 'Z']):

                                

                # progressive loop
                for I, Input in enumerate(self.Input):

                    
                    tree = Input.MultiAna.GetTree("ana")
                    Superpose = "" if not I else "same"

                    
                    """

                    # momentum variable
                    if "MC_Boff" not in Input.Title:
                        momVar = "seletrk_bhat_inip" if HAT == "that" else "seletrk_that_inip"
                    else:
                        momVar = "truetrk_crossing_bhat_inip" if HAT == "that" else "truetrk_crossing_that_inip"
                    """

                    for icut in range(len(CutList)):
                        self.Canv.Clear()
                        self.Canv.SetGrid() 
                    
                        var = (
                        f"seletrk_proj_{OTHERHAT}{HAT}_inipos[{index}]"
                        )



                    
                        denom = f" (seletrk_proj_{OTHERHAT}{HAT}_inipos[0]!=-999)"
                        num   = denom + "&& (" + CutList[icut] + ")"

                            


                        # ==============================
                        # Histograms
                        # ==============================
                        hDen = ROOT.TH1F(
                            f"hDen_{Input.Title}_{HAT}_{I}",
                            "",
                            25, minpos[index], maxpos[index]
                        )

                        hNum = ROOT.TH1F(
                            f"hNum_{Input.Title}_{HAT}_{I}",
                            "",
                            25, minpos[index], maxpos[index]
                        )

                        hDen.Sumw2()
                        hNum.Sumw2()
                        

                        tree.Project(hDen.GetName(), var, denom)
                        tree.Project(hNum.GetName(), var, num)

                        # ==============================
                        # Style
                        # ==============================
                        hDen.SetLineColor(ROOT.kGray+2)
                        hDen.SetFillColor(ROOT.kGray)
                        hDen.SetFillStyle(1001)
                        hDen.SetLineWidth(1)
                        hDen.SetStats(0)
                        hNum.SetStats(0)
                        

                        hNum.SetLineColor(ROOT.kRed)
                        hNum.SetLineWidth(2)
                        hNum.SetFillStyle(0)   # no fill (step only)


                        hDen.SetTitle(
                            f"{HAT} {Input.Title} (without -999 peak)  \n + {namecuts[icut]};"
                            f"{HAT} Projection entrance {pos} [mm];Entries"
                        )
                        
                        hDen.Draw("HIST")
                        hNum.Draw("HIST SAME")

                        
                        
                        leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                        
                        leg.SetTextSize(0.03)

                        leg.AddEntry(hDen, "Denominator population", "f")
                        leg.AddEntry(hNum, "Numerator population", "l")

                        leg.Draw()  


                        self.PrintPDF(OutputName, f"{HAT}_Cum_histosVsPos{pos}_Prog_cut{icut:02d}")
                            



        self.ClosePDF(OutputName)





        

   # =====================================
    def Plot_MatchEffiVsMomentum(self, Options = ""):

        print('\n\n\nMatchEffiVsMomentum\n\n\n')
        OptList = Options.split(',')
        MomentumConstraint = self.MomentumConstraint
        # Open the pdf file
        OutputName = self.OutputName + '_MatchEffiVsMomentum'
        if "SameSide" in OptList:
            OutputName = OutputName + '_SameSide'
        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"],["bhat", "bhat_ini"]]

        ###################################
        for b,Bin in enumerate([10,1]):
            self.Canv.Clear()
            self.Canv.SetGrid()
            MinY = 0.5
            if b == 1:
                self.Canv.Divide(2,2)
                MinY = 0.5
            for t,HATName in enumerate(HATVars):
                if b == 1:
                    self.Canv.cd(t+1)
                extraCut = ""
                for I,Input in enumerate(self.Input):
                    
                    
                    # First plot
                    # Special treatment for first plot
                    if not I:
                        Superpose = ""
                    else:
                        Superpose = "same"
                    HAT = HATName[0]
                    OTHERHAT = HATVars[t-1][0]
                    VAR = HATName[1]
                    
                    if "MC_Boff" not in Input.Title:
                        if HAT == 'that':
                            momVar = "seletrk_bhat_inip"
                            MomentumConstraint = self.MomentumConstraint
                        if HAT == 'bhat':
                            momVar = "seletrk_that_inip"
                            MomentumConstraint = self.MomentumConstraint + 200
                    else:
                        if HAT == 'that':
                            momVar = "truetrk_crossing_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "truetrk_crossing_that_inip"
                    
                    if "MC_Boff" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                    #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inip != -999'
                        
                        ' && seletrk_proj_' + OTHERHAT + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0] < 50 && seletrk_proj_' + OTHERHAT + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2] < 100)'
                        )
                    
                    
                    # ==============================
                    # Variable
                    # ==============================
                    if HAT == 'that':
                        var = "seletrk_that_inip"
                    if HAT == 'bhat':
                        var = "seletrk_bhat_inip"

                    self.Draw.DrawEff(self.Input[I].MultiAna, var,Bin,MomentumConstraint,6000, extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +f" efficiency;{HAT} entry Momentum [MeV/c]")
                        HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.95,1.002)
                    if b == 1:
                        Effi = "Efficiency"
                        if "SameSide" in OptList:
                            Effi = Effi+" SameSide"
                        RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                        Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                        x = ctypes.c_double(0)
                        y = ctypes.c_double(0)
                        Plot.GetPoint(0, x, y)
                        yLow = Plot.GetErrorYlow(0)
                        yHigh = Plot.GetErrorYhigh(0)
                        Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                        print(RetText+" = "+Results)
                        
                        tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                        print("\n\nTree:", tree)
                        print("Total:", tree.GetEntries())        
                        print("Denominator:", tree.GetEntries(extraCutDenom))
                        print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                if b == 0:
                    self.PrintPDF(OutputName, HAT+'MatchEffiVsMom')
                    
                if b == 1:
                    self.PrintPDF(OutputName, HAT+'MatchEffiVsMom')
        
        self.ClosePDF(OutputName)



    # =====================================
    def Plot_MatchEffiVsPosition(self, Options = ""):
        
        print('\n\n\nMatchEffiVsPosition\n\n\n')
        OptList = Options.split(',')
        # Open the pdf file
        OutputName = self.OutputName + '_MatchEffiVsPosition'
        MomentumConstraint = self.MomentumConstraint
        if "SameSide" in OptList:
            OutputName = OutputName + '_SameSide'
        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"],["bhat", "bhat_ini"]]
        
        minpos = [-1000, -1200, -3000]
        maxpos = [1000, 1200, -1000]


        ###################################
        for b,Bin in enumerate([25,1]):
            self.Canv.Clear()
            self.Canv.SetGrid()
            MinY = 0.5
            if b == 1:
                self.Canv.Divide(2,2)
                MinY = 0.5
            for t,HATName in enumerate(HATVars):
                
                for index,pos in enumerate(['X','Y','Z']):
                
                    if b == 1:
                        self.Canv.cd(t+1)
                    for I,Input in enumerate(self.Input):
                        
                        
                        # First plot
                        # Special treatment for first plot
                        if not I:
                            Superpose = ""
                        else:
                            Superpose = "same"
                        HAT = HATName[0]
                        OTHERHAT = HATVars[t-1][0]
                        VAR = HATName[1]

                        if "MC_Boff" not in Input.Title:
                            if HAT == 'that':
                                momVar = "seletrk_bhat_inip"
                                MomentumConstraint = self.MomentumConstraint
                            if HAT == 'bhat':
                                momVar = "seletrk_that_inip"
                                MomentumConstraint = self.MomentumConstraint + 200
                        else:
                            if HAT == 'that':
                                momVar = "truetrk_crossing_bhat_inip"
                            if HAT == 'bhat':
                                momVar = "truetrk_crossing_that_inip"

                        if "MC_Boff" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"


                        #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inip != -999'
                         
                            ' && seletrk_proj_' + OTHERHAT + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0] < 50 && seletrk_proj_' + OTHERHAT + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2] < 100)'

                            
                            )


                        self.Draw.DrawEff(self.Input[I].MultiAna, 'seletrk_proj_' + OTHERHAT + HAT + f"_inipos[{index}]",Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        
                        if not I:
                            HATvsMomEffi = self.Draw.GetLastGraph()
                            FixStyle()
                            HATvsMomEffi.SetTitle(HAT +" efficiency;" + VAR + f" projection entry {pos} [mm]")
                            HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.5,1.002)
                        if b == 1:
                            Effi = "Efficiency"
                            if "SameSide" in OptList:
                                Effi = Effi+" SameSide"
                            RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                            Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                            x = ctypes.c_double(0)
                            y = ctypes.c_double(0)
                            Plot.GetPoint(0, x, y)
                            yLow = Plot.GetErrorYlow(0)
                            yHigh = Plot.GetErrorYhigh(0)
                            Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                            print(RetText+" = "+Results)
                            
                            tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                            print("\n\nTree:", tree)
                            print("Total:", tree.GetEntries())        
                            print("Denominator:", tree.GetEntries(extraCutDenom))
                            print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                    if b == 0:
                        self.PrintPDF(OutputName, HAT+f"MatchEffiVsPos{pos}")

                    if b == 1:
                        self.PrintPDF(OutputName, HAT+f"MatchEffiVsPos{pos}")



                for index,pos in enumerate(['X','Y','Z']):
                
                    if b == 1:
                        self.Canv.cd(t+1)
                    for I,Input in enumerate(self.Input):
                        
                        
                        # First plot
                        # Special treatment for first plot
                        if not I:
                            Superpose = ""
                        else:
                            Superpose = "same"
                        HAT = HATName[0]
                        OTHERHAT = HATVars[t-1][0]
                        VAR = HATName[1]

                        if "MC_Boff" not in Input.Title:
                            if HAT == 'that':
                                momVar = "seletrk_bhat_inip"
                                MomentumConstraint = self.MomentumConstraint
                            if HAT == 'bhat':
                                momVar = "seletrk_that_inip"
                                MomentumConstraint = self.MomentumConstraint + 200
                        else:
                            if HAT == 'that':
                                momVar = "truetrk_crossing_bhat_inip"
                            if HAT == 'bhat':
                                momVar = "truetrk_crossing_that_inip"

                        if "MC_Boff" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                        #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inip != -999'
                            
                            ' && seletrk_proj_' + OTHERHAT + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0] < 50 && seletrk_proj_' + OTHERHAT + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2] < 100)'

                            
                            )


                        if HAT == 'that':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_that_finpos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        if HAT == 'bhat':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_bhat_inipos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        
                        if not I:
                            HATvsMomEffi = self.Draw.GetLastGraph()
                            FixStyle()
                            HATvsMomEffi.SetTitle(HAT +" efficiency;" + HAT + f" / {HAT} acutal {pos} [mm]")
                            HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.5,1.002)
                        if b == 1:
                            Effi = "Efficiency"
                            if "SameSide" in OptList:
                                Effi = Effi+" SameSide"
                            RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                            Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                            x = ctypes.c_double(0)
                            y = ctypes.c_double(0)
                            Plot.GetPoint(0, x, y)
                            yLow = Plot.GetErrorYlow(0)
                            yHigh = Plot.GetErrorYhigh(0)
                            Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                            print(RetText+" = "+Results)
                            
                            tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                            print("\n\nTree:", tree)
                            print("Total:", tree.GetEntries())        
                            print("Denominator:", tree.GetEntries(extraCutDenom))
                            print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                    if b == 0:
                        self.PrintPDF(OutputName, HAT+f"MatchEffiVsPos{pos}")

                    if b == 1:
                        self.PrintPDF(OutputName, HAT+f"MatchEffiVsPos{pos}")


                for index,pos in enumerate(['X','Y','Z']):
                
                    if b == 1:
                        self.Canv.cd(t+1)
                    for I,Input in enumerate(self.Input):
                        
                        
                        # First plot
                        # Special treatment for first plot
                        if not I:
                            Superpose = ""
                        else:
                            Superpose = "same"
                        HAT = HATName[0]
                        OTHERHAT = HATVars[t-1][0]
                        VAR = HATName[1]

                        if "MC_Boff" not in Input.Title:
                            if HAT == 'that':
                                momVar = "seletrk_bhat_inip"
                                MomentumConstraint = self.MomentumConstraint
                            if HAT == 'bhat':
                                momVar = "seletrk_that_inip"
                                MomentumConstraint = self.MomentumConstraint + 200
                        else:
                            if HAT == 'that':
                                momVar = "truetrk_crossing_bhat_inip"
                            if HAT == 'bhat':
                                momVar = "truetrk_crossing_that_inip"

                        if "MC_Boff" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                        #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inip != -999'
                            
                            ' && seletrk_proj_' + OTHERHAT + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0] < 50 && seletrk_proj_' + OTHERHAT + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2] < 100)'

                            
                            )


                        if HAT == 'that':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_sfg_inipos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        if HAT == 'bhat':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_sfg_finpos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'PUR',self.Input[I].Title)
                        
                        if not I:
                            HATvsMomEffi = self.Draw.GetLastGraph()
                            FixStyle()
                            HATvsMomEffi.SetTitle(HAT +" efficiency;" + HAT + f" / SFG projection origin {pos} [mm]")
                            HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.5,1.002)
                        if b == 1:
                            Effi = "Efficiency"
                            if "SameSide" in OptList:
                                Effi = Effi+" SameSide"
                            RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                            Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                            x = ctypes.c_double(0)
                            y = ctypes.c_double(0)
                            Plot.GetPoint(0, x, y)
                            yLow = Plot.GetErrorYlow(0)
                            yHigh = Plot.GetErrorYhigh(0)
                            Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                            print(RetText+" = "+Results)
                            
                            tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                            print("\n\nTree:", tree)
                            print("Total:", tree.GetEntries())        
                            print("Denominator:", tree.GetEntries(extraCutDenom))
                            print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                    if b == 0:
                        self.PrintPDF(OutputName, HAT+f"MatchEffiVsPos{pos}")

                    if b == 1:
                        self.PrintPDF(OutputName, HAT+f"MatchEffiVsPos{pos}")


        self.ClosePDF(OutputName)


    # =====================================
    def Plot_EffiVsLength(self, Options = ""):
        
        print('\n\n\nEffiVsLength\n\n\n')
        
        OptList = Options.split(',')
        # Open the pdf file
        OutputName = self.OutputName + '_EffiVsLength'
        MomentumConstraint = self.MomentumConstraint
        if "SameSide" in OptList:
            OutputName = OutputName + '_SameSide'
        self.OpenPDF(OutputName)

        HATVars = [["that", "that"],["bhat", "bhat"]]

        ###################################
        for b,Bin in enumerate([5,1]):
            self.Canv.Clear()
            self.Canv.SetGrid()
            MinY = 0.5
            if b == 1:
                self.Canv.Divide(2,2)
                MinY = 0.5
            for t,HATName in enumerate(HATVars):
                if b == 1:
                    self.Canv.cd(t+1)
                extraCut = ""
                for I,Input in enumerate(self.Input):
                    
                    
                    # First plot
                    # Special treatment for first plot
                    if not I:
                        Superpose = ""
                    else:
                        Superpose = "same"
                    HAT = HATName[0]
                    OTHERHAT = HATVars[t-1][0]
                    VAR = HATName[1]
                    
                    if "MC_Boff" not in Input.Title:
                        if HAT == 'that':
                            momVar = "seletrk_bhat_inip"
                            MomentumConstraint = self.MomentumConstraint
                        if HAT == 'bhat':
                            momVar = "seletrk_that_inip"
                            MomentumConstraint = self.MomentumConstraint + 200
                    else:
                        if HAT == 'that':
                            momVar = "truetrk_crossing_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "truetrk_crossing_that_inip"
                
                    if "MC_Boff" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                    #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inip != -999'
                        
                        ')'
                    )

                    
                    self.Draw.DrawEff(
                        Input.MultiAna,
                        'sqrt('
                        '         (pow(seletrk_proj_' + OTHERHAT + VAR + '_finpos[0]-seletrk_proj_' + OTHERHAT + VAR + '_inipos[0],2) +'
                        '          pow(seletrk_proj_' + OTHERHAT + VAR + '_finpos[1]-seletrk_proj_' + OTHERHAT + VAR + '_inipos[1],2))'
                        ')',
                        Bin, 0, 1000,
                        extraCutNum,
                        extraCutDenom,
                        Superpose,
                        'PUR',
                        Input.Title
                    )
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +" efficiency;" + VAR + " expected length [mm]")
                        HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.0,1.002)
                    
                    if b == 1:
                        Effi = "Efficiency"
                        if "SameSide" in OptList:
                            Effi = Effi+" SameSide"
                        RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                        Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                        x = ctypes.c_double(0)
                        y = ctypes.c_double(0)
                        Plot.GetPoint(0, x, y)
                        yLow = Plot.GetErrorYlow(0)
                        yHigh = Plot.GetErrorYhigh(0)
                        Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                        print(RetText+" = "+Results)
                        
                        tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                        print("\n\nTree:", tree)
                        print("Total:", tree.GetEntries())        
                        print("Denominator:", tree.GetEntries(extraCutDenom))
                        print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')
                HATvsMomEffi.GetHistogram().GetXaxis().SetRangeUser(0, 1000)
                HATvsMomEffi.GetHistogram().GetXaxis().SetNdivisions(505)
                if b == 0:
                    self.PrintPDF(OutputName, HAT+'EffiVsLength')
                    
                if b == 1:
                    self.PrintPDF(OutputName, HAT+'EffiVsLength')
        
        self.ClosePDF(OutputName)



    # =====================================
    def Plot__EffiVsSFGNodes(self, Options = ""):
        
        print('\n\n\_EffiVsSFGNodes\n\n\n')
        
        OptList = Options.split(',')
        # Open the pdf file
        OutputName = self.OutputName + '_EffiVsSFGNodes'
        MomentumConstraint = self.MomentumConstraint
        if "SameSide" in OptList:
            OutputName = OutputName + '_SameSide'
        self.OpenPDF(OutputName)

        HATVars = [["that", "that"],["bhat", "bhat"]]

        ###################################
        for b,Bin in enumerate([101,1]):
            self.Canv.Clear()
            self.Canv.SetGrid()
            MinY = 0.5
            if b == 1:
                self.Canv.Divide(2,2)
                MinY = 0.5
            for t,HATName in enumerate(HATVars):
                if b == 1:
                    self.Canv.cd(t+1)
                extraCut = ""
                for I,Input in enumerate(self.Input):
                    
                    
                    # First plot
                    # Special treatment for first plot
                    if not I:
                        Superpose = ""
                    else:
                        Superpose = "same"
                    HAT = HATName[0]
                    OTHERHAT = HATVars[t-1][0]
                    VAR = HATName[1]
                    
                    if "MC_Boff" not in Input.Title:
                        if HAT == 'that':
                            momVar = "seletrk_bhat_inip"
                            MomentumConstraint = self.MomentumConstraint
                        if HAT == 'bhat':
                            momVar = "seletrk_that_inip"
                            MomentumConstraint = self.MomentumConstraint + 200
                    else:
                        if HAT == 'that':
                            momVar = "truetrk_crossing_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "truetrk_crossing_that_inip"
                
                    if "MC_Boff" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                    #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inip != -999'
                        
                        ')'
                    )

                    
                    self.Draw.DrawEff(
                        Input.MultiAna,
                        'seletrk_nsfgnode',
                        Bin, 0, 100,
                        extraCutNum,
                        extraCutDenom,
                        Superpose,
                        'PUR',
                        Input.Title
                    )
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +" efficiency;" + " number of SFG nodes")
                        HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.0,1.002)
                        HATvsMomEffi.GetXaxis().SetLimits(0.0, 100.0)
                    if b == 1:
                        Effi = "Efficiency"
                        if "SameSide" in OptList:
                            Effi = Effi+" SameSide"
                        RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                        Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                        x = ctypes.c_double(0)
                        y = ctypes.c_double(0)
                        Plot.GetPoint(0, x, y)
                        yLow = Plot.GetErrorYlow(0)
                        yHigh = Plot.GetErrorYhigh(0)
                        Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                        print(RetText+" = "+Results)
                        
                        tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                        print("\n\nTree:", tree)
                        print("Total:", tree.GetEntries())        
                        print("Denominator:", tree.GetEntries(extraCutDenom))
                        print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')

                if b == 0:
                    self.PrintPDF(OutputName, HAT+'EffiVsSFGNodes')
                    
                if b == 1:
                    self.PrintPDF(OutputName, HAT+'EffiVsSFGNodes')
        
        self.ClosePDF(OutputName)




    # =====================================
    def Plot_EffiMap_XZ(self, Options=""):

        print("\n\n\nEffiMap_XZ\n\n\n")

        OptList = Options.split(',')

        OutputName = self.OutputName + "_EffiMap_XZ"
        MomentumConstraint = self.MomentumConstraint

        if "SameSide" in OptList:
            OutputName += "_SameSide"

        self.OpenPDF(OutputName)

        # HAT definitions (same logic as your code)
        HATVars = [["that", "that"], ["bhat", "bhat"]]

        # Binning (ADJUST TO YOUR GEOMETRY)
        nx, xmin, xmax = 25, -1000, 1000   # X [mm]
        nz, zmin, zmax = 25, -3000, -1000   # Z [mm]

        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetPalette(ROOT.kViridis)

        # =====================================
        for t,HATName in enumerate(HATVars):
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]
            


            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetRightMargin(0.15)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)
                
                tree = Input.MultiAna.GetTree("ana")
                if not tree:
                    continue

                # Momentum variable
                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVar = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVar = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVar = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVar = "truetrk_crossing_that_inip"

                # =====================================
                # Cuts (copied & aligned with your EffiVsLength)
                extraCutDenom = (
                    f"({momVar} >= {MomentumConstraint}"
                    f" && seletrk_nsfgseg == 1 && fabs(seletrk_" + OTHERHAT + "_pullmu) <1e6"
                    f" && seletrk_proj_{OTHERHAT}{HAT}_inipos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[2] != -999"
                    f" && seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[2] != -999"
                    f" && (sqrt(pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[1]"
                    f" - seletrk_proj_{OTHERHAT}{HAT}_inipos[1],2)"
                    f" + pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[2]"
                    f" - seletrk_proj_{OTHERHAT}{HAT}_inipos[2],2)) >= 300)"
                    f" && seletrk_proj_{OTHERHAT}{HAT}_inipos[0]"
                    f" * seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != 1e6"
                    f" && (fabs(seletrk_proj_{OTHERHAT}{HAT}_inipos[1]-402.9600)<=0.1"
                    f" || fabs(seletrk_proj_{OTHERHAT}{HAT}_inipos[1]--398.4600)<=0.1))"
                )


                #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                extraCutNum = extraCutDenom + (
                    f' && seletrk_' + HAT + '_inip != -999'
                )

                # =====================================
                # Histograms
                hDen = ROOT.TH2D(
                    f"hDen_{HAT}_{I}",
                    f";{HAT} Projection inipos X [mm];{HAT} Projection inipos Z [mm]",
                    nx, xmin, xmax,
                    nz, zmin, zmax
                )

                hNum = ROOT.TH2D(
                    f"hNum_{HAT}_{I}",
                    f";f{HAT} Projection inipos X [mm];{HAT} Projection inipos Z [mm]",
                    nx, xmin, xmax,
                    nz, zmin, zmax
                )

                hDen.Sumw2()
                hNum.Sumw2()

                # Expressions (ROOT wants y:x)
                xexpr = f"seletrk_proj_{OTHERHAT}{HAT}_inipos[0]"
                zexpr = f"seletrk_proj_{OTHERHAT}{HAT}_inipos[2]"
                expr  = f"{zexpr}:{xexpr}"

                # =====================================
                # Fill histograms
                tree.Draw(f"{expr}>>{hDen.GetName()}", extraCutDenom, "goff")
                tree.Draw(f"{expr}>>{hNum.GetName()}", extraCutNum,  "goff")

                # =====================================
                # Efficiency map
                hEff = hNum.Clone(f"hEff_{HAT}_{I}")
                hEff.SetTitle(
                    f"{HAT} efficiency map ({Input.Title});"
                    f"{HAT} Projection inipos X [mm];{HAT} Projection inipos Z [mm]"
                )

                hEff.Divide(hNum, hDen, 1.0, 1.0, "")  # gaussian errors
                hEff.SetMinimum(0.5)
                hEff.SetMaximum(1.0)

                # =====================================
                # Draw
                hEff.Draw("COLZ")

                self.PrintPDF(OutputName, f"{Input.Title}_{HAT}_EffiMap_XZ")
                






                self.Canv.Clear()
                self.Canv.SetRightMargin(0.15)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)


                if HAT == 'that':
                    # =====================================
                    # Histograms
                    hDen2 = ROOT.TH2D(
                        f"hDen_SFG_{I}",
                        f";SFG inipos X [mm];SFG inipos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    hNum2 = ROOT.TH2D(
                        f"hNum_SFG_{I}",
                        f";SFG inipos X [mm];SFG inipos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    # Expressions (ROOT wants y:x)
                    xexpr2 = f"seletrk_sfg_inipos[0]"
                    zexpr2 = f"seletrk_sfg_inipos[2]"
                    expr2  = f"{zexpr2}:{xexpr2}"
                
                if HAT == 'bhat':
                    # =====================================
                    # Histograms
                    hDen2 = ROOT.TH2D(
                        f"hDen_SFG_{I}",
                        f";SFG finpos X [mm];SFG finpos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    hNum2 = ROOT.TH2D(
                        f"hNum_SFG_{I}",
                        f";SFG finpos X [mm];SFG finpos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    # Expressions (ROOT wants y:x)
                    xexpr2 = f"seletrk_sfg_finpos[0]"
                    zexpr2 = f"seletrk_sfg_finpos[2]"
                    expr2  = f"{zexpr2}:{xexpr2}"
                    
                
                
                hDen2.Sumw2()
                hNum2.Sumw2()


                if HAT == 'that':
                    # =====================================
                    # Fill histograms
                    tree.Draw(f"{expr2}>>{hDen2.GetName()}", extraCutDenom, "goff")
                    tree.Draw(f"{expr2}>>{hNum2.GetName()}", extraCutNum,  "goff")

                    # =====================================
                    # Efficiency map
                    hEff2 = hNum2.Clone(f"hEff_SFG_{I}")
                    hEff2.SetTitle(
                        f"SFG efficiency map ({Input.Title});"
                        f"SFG inipos X [mm];SFG inipos Z [mm]"
                    )
                    
                if HAT == 'bhat':
                    # =====================================
                    # Fill histograms
                    tree.Draw(f"{expr2}>>{hDen2.GetName()}", extraCutDenom, "goff")
                    tree.Draw(f"{expr2}>>{hNum2.GetName()}", extraCutNum,  "goff")

                    # =====================================
                    # Efficiency map
                    hEff2 = hNum2.Clone(f"hEff_SFG_{I}")
                    hEff2.SetTitle(
                        f"SFG efficiency map ({Input.Title});"
                        f"SFG finpos X [mm];SFG finpos Z [mm]"
                    )

                hEff2.Divide(hNum2, hDen2, 1.0, 1.0, "")  # gaussian errors
                hEff2.SetMinimum(0.5)
                hEff2.SetMaximum(1.0)

                # =====================================
                # Draw
                hEff2.Draw("COLZ")

                self.PrintPDF(OutputName, f"{Input.Title}_SFG_EffiMap_XZ")
                


        self.ClosePDF(OutputName)





    # =====================================
    def Plot_MatchEffiMap_XZ(self, Options=""):

        print("\n\n\nMatchEffiMap_XZ\n\n\n")

        OptList = Options.split(',')

        OutputName = self.OutputName + "_MatchEffiMap_XZ"
        MomentumConstraint = self.MomentumConstraint

        if "SameSide" in OptList:
            OutputName += "_SameSide"

        self.OpenPDF(OutputName)

        # HAT definitions (same logic as your code)
        HATVars = [["that", "that_fin"], ["bhat", "bhat_ini"]]

        # Binning (ADJUST TO YOUR GEOMETRY)
        nx, xmin, xmax = 25, -1000, 1000   # X [mm]
        nz, zmin, zmax = 25, -3000, -1000   # Z [mm]

        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetPalette(ROOT.kViridis)

        # =====================================
        for t,HATName in enumerate(HATVars):

            
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]
            
            EffX_list = []
            EffZ_list = []


            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetRightMargin(0.15)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)

                tree = Input.MultiAna.GetTree("ana")
                if not tree:
                    continue

                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVar = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVar = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVar = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVar = "truetrk_crossing_that_inip"
                

                # Momentum variable
                if "MC_Boff" not in Input.Title:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                else:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                extraCutNum = extraCutDenom + "&&"  + (
                '(seletrk_' + HAT + '_inip != -999'
                
                ' && seletrk_proj_' + OTHERHAT + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0] < 50 && seletrk_proj_' + OTHERHAT + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2] < 100)'
                
                )

                # =====================================
                # Histograms
                hDen = ROOT.TH2D(
                    f"hDen_{HAT}_{I}",
                    f";{HAT} Projection inipos X [mm];{HAT} Projection inipos Z [mm]",
                    nx, xmin, xmax,
                    nz, zmin, zmax
                )

                hNum = ROOT.TH2D(
                    f"hNum_{HAT}_{I}",
                    f";f{HAT} Projection inipos X [mm];{HAT} Projection inipos Z [mm]",
                    nx, xmin, xmax,
                    nz, zmin, zmax
                )

                hDen.Sumw2()
                hNum.Sumw2()

                # Expressions (ROOT wants y:x)
                xexpr = f"seletrk_proj_{OTHERHAT}{HAT}_inipos[0]"
                zexpr = f"seletrk_proj_{OTHERHAT}{HAT}_inipos[2]"
                expr  = f"{zexpr}:{xexpr}"

                # =====================================
                # Fill histograms
                tree.Draw(f"{expr}>>{hDen.GetName()}", extraCutDenom, "goff")
                tree.Draw(f"{expr}>>{hNum.GetName()}", extraCutNum,  "goff")

                # =====================================
                # Efficiency map
                hEff = hNum.Clone(f"hEff_{HAT}_{I}")
                hEff.SetTitle(
                    f"{HAT} efficiency map ({Input.Title});"
                    f"{HAT} Projection inipos X [mm];{HAT} Projection inipos Z [mm]"
                )

                hEff.Divide(hNum, hDen, 1.0, 1.0, "")  # gaussian errors
                hEff.SetMinimum(0.5)
                hEff.SetMaximum(1.0)

                # =====================================
                # Draw
                hEff.Draw("COLZ")

                self.PrintPDF(OutputName, f"{Input.Title}_{HAT}_MatchEffiMap_XZ")



                self.Canv.Clear()
                self.Canv.SetRightMargin(0.15)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)


                if HAT == 'that':
                    # =====================================
                    # Histograms
                    hDen2 = ROOT.TH2D(
                        f"hDen_SFG_{I}",
                        f";SFG inipos X [mm];SFG inipos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    hNum2 = ROOT.TH2D(
                        f"hNum_SFG_{I}",
                        f";SFG inipos X [mm];SFG inipos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    # Expressions (ROOT wants y:x)
                    xexpr2 = f"seletrk_sfg_inipos[0]"
                    zexpr2 = f"seletrk_sfg_inipos[2]"
                    expr2  = f"{zexpr2}:{xexpr2}"
                
                if HAT == 'bhat':
                    # =====================================
                    # Histograms
                    hDen2 = ROOT.TH2D(
                        f"hDen_SFG_{I}",
                        f";SFG finpos X [mm];SFG finpos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    hNum2 = ROOT.TH2D(
                        f"hNum_SFG_{I}",
                        f";SFG finpos X [mm];SFG finpos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    # Expressions (ROOT wants y:x)
                    xexpr2 = f"seletrk_sfg_finpos[0]"
                    zexpr2 = f"seletrk_sfg_finpos[2]"
                    expr2  = f"{zexpr2}:{xexpr2}"
                    
                
                
                hDen2.Sumw2()
                hNum2.Sumw2()


                if HAT == 'that':
                    # =====================================
                    # Fill histograms
                    tree.Draw(f"{expr2}>>{hDen2.GetName()}", extraCutDenom, "goff")
                    tree.Draw(f"{expr2}>>{hNum2.GetName()}", extraCutNum,  "goff")

                    # =====================================
                    # Efficiency map
                    hEff2 = hNum2.Clone(f"hEff_SFG_{I}")
                    hEff2.SetTitle(
                        f"SFG efficiency map ({Input.Title});"
                        f"SFG inipos X [mm];SFG inipos Z [mm]"
                    )
                    
                if HAT == 'bhat':
                    # =====================================
                    # Fill histograms
                    tree.Draw(f"{expr2}>>{hDen2.GetName()}", extraCutDenom, "goff")
                    tree.Draw(f"{expr2}>>{hNum2.GetName()}", extraCutNum,  "goff")

                    # =====================================
                    # Efficiency map
                    hEff2 = hNum2.Clone(f"hEff_SFG_{I}")
                    hEff2.SetTitle(
                        f"SFG efficiency map ({Input.Title});"
                        f"SFG finpos X [mm];SFG finpos Z [mm]"
                    )

                hEff2.Divide(hNum2, hDen2, 1.0, 1.0, "")  # gaussian errors
                hEff2.SetMinimum(0.5)
                hEff2.SetMaximum(1.0)

                # =====================================
                # Draw
                hEff2.Draw("COLZ")

                self.PrintPDF(OutputName, f"{Input.Title}_SFG_MatchEffiMap_XZ")
                
                
                # =====================================
                # Efficiency vs X
                hDenX = hDen.ProjectionX(f"hDenX_{HAT}_{I}")
                hNumX = hNum.ProjectionX(f"hNumX_{HAT}_{I}")

                hEffX = hNumX.Clone(f"hEffX_{HAT}_{I}")
                hEffX.Divide(hNumX, hDenX, 1.0, 1.0, "B")  # same error model as 2D

                hEffX.SetTitle(
                    f"{HAT} efficiency vs X ({Input.Title});"
                    f"{HAT} Projection inipos X [mm];Efficiency"
                )
                
                yminX, ymaxX = GetEffHistMinMax(hEffX)

                # Add margins
                dyX = ymaxX - yminX

                hEffX.SetMinimum(max(0.0, yminX - 0.1 * dyX))
                hEffX.SetMaximum(1.02)
                hEffX.SetMarkerStyle(20)
                hEffX.SetMarkerSize(0.5)

                self.Canv.Clear()
                self.Canv.SetGrid()
                hEffX.Draw("E1")
                
                EffX_list.append(hEffX.Clone(f"hEffX_{HAT}_{Input.Title}"))

                self.PrintPDF(OutputName, f"{Input.Title}_{HAT}_MatchEffiVsX")
                
                
                
                # Style
                hDenX.SetLineColor(ROOT.kGray+2)
                hDenX.SetFillColor(ROOT.kGray)
                hDenX.SetFillStyle(1001)
                hDenX.SetLineWidth(1)

                hNumX.SetLineColor(ROOT.kRed)
                hNumX.SetLineWidth(2)
                hNumX.SetFillStyle(0)

                # Title
                hDenX.SetTitle(
                    f"{HAT} X projection ({Input.Title});"
                    f"{HAT} Projection inipos X [mm];Entries"
                )

                # Draw
                self.Canv.Clear()
                self.Canv.SetGrid()

                hDenX.Draw("HIST")
                hNumX.Draw("HIST SAME")

                self.Canv.BuildLegend()
                self.PrintPDF(OutputName, f"{Input.Title}_{HAT}_XZ_XProj_NumDen")
                
                
                
                
                # =====================================
                # Efficiency vs Z
                hDenZ = hDen.ProjectionY(f"hDenZ_{HAT}_{I}")
                hNumZ = hNum.ProjectionY(f"hNumZ_{HAT}_{I}")

                hEffZ = hNumZ.Clone(f"hEffZ_{HAT}_{I}")
                hEffZ.Divide(hNumZ, hDenZ, 1.0, 1.0, "B")

                hEffZ.SetTitle(
                    f"{HAT} efficiency vs Z ({Input.Title});"
                    f"{HAT} Projection inipos Z [mm];Efficiency"
                )
                
                yminZ, ymaxZ = GetEffHistMinMax(hEffZ)

                # Add margins
                dyZ = ymaxZ - yminZ

                hEffZ.SetMinimum(max(0.0, yminZ - 0.1 * dyZ))
                hEffZ.SetMaximum(1.02)
                hEffZ.SetMarkerStyle(20)
                hEffZ.SetMarkerSize(0.5)

                self.Canv.Clear()
                self.Canv.SetGrid()
                hEffZ.Draw("E1")
                EffZ_list.append(hEffZ.Clone(f"hEffZ_{HAT}_{Input.Title}"))


                self.PrintPDF(OutputName, f"{Input.Title}_{HAT}_MatchEffiVsZ")
                
                
                
                # Style
                hDenZ.SetLineColor(ROOT.kGray+2)
                hDenZ.SetFillColor(ROOT.kGray)
                hDenZ.SetFillStyle(1001)
                hDenZ.SetLineWidth(1)

                hNumZ.SetLineColor(ROOT.kRed)
                hNumZ.SetLineWidth(2)
                hNumZ.SetFillStyle(0)

                # Title
                hDenZ.SetTitle(
                    f"{HAT} Z projection ({Input.Title});"
                    f"{HAT} Projection inipos Z [mm];Entries"
                )

                # Draw
                self.Canv.Clear()
                self.Canv.SetGrid()

                hDenZ.Draw("HIST")
                hNumZ.Draw("HIST SAME")

                self.Canv.BuildLegend()
                self.PrintPDF(OutputName, f"{Input.Title}_{HAT}_XZ_ZProj_NumDen")


            # =====================================
            # Superimposed efficiency vs X (all samples)
            self.Canv.Clear()
            self.Canv.SetGrid()

            colors = [ROOT.kBlack, ROOT.kRed, ROOT.kBlue, ROOT.kGreen+2,
                    ROOT.kMagenta, ROOT.kOrange+1]

            ymin, ymax = 1.0, 0.0

            for i, h in enumerate(EffX_list):
                h.SetLineColor(colors[i % len(colors)])
                h.SetMarkerColor(colors[i % len(colors)])
                h.SetMarkerStyle(20 + i)
                h.SetMarkerSize(0.6)

                lo, hi = GetEffHistMinMax(h)
                ymin = min(ymin, lo)
                ymax = max(ymax, hi)

            # Axis scaling
            dy = ymax - ymin
            EffX_list[0].SetMinimum(max(0.0, ymin - 0.1 * dy))
            EffX_list[0].SetMaximum(min(1.05, ymax + 0.1 * dy))

            # Titles
            EffX_list[0].SetTitle(
                f"{HAT} efficiency vs X (all samples);"
                f"{HAT} Projection inipos X [mm];Efficiency"
            )

            # Draw
            EffX_list[0].Draw("E1")
            for h in EffX_list[1:]:
                h.Draw("E1 SAME")

            self.Canv.BuildLegend()
            self.PrintPDF(OutputName, f"{HAT}_MatchEffiVsX_AllSamples")
            
            
            # =====================================
            # Superimposed efficiency vs Z (all samples)
            self.Canv.Clear()
            self.Canv.SetGrid()

            ymin, ymax = 1.0, 0.0

            for i, h in enumerate(EffZ_list):
                h.SetLineColor(colors[i % len(colors)])
                h.SetMarkerColor(colors[i % len(colors)])
                h.SetMarkerStyle(20 + i)
                h.SetMarkerSize(0.6)

                lo, hi = GetEffHistMinMax(h)
                ymin = min(ymin, lo)
                ymax = max(ymax, hi)

            dy = ymax - ymin
            EffZ_list[0].SetMinimum(max(0.0, ymin - 0.1 * dy))
            EffZ_list[0].SetMaximum(min(1.05, ymax + 0.1 * dy))

            EffZ_list[0].SetTitle(
                f"{HAT} efficiency vs Z (all samples);"
                f"{HAT} Projection inipos Z [mm];Efficiency"
            )

            EffZ_list[0].Draw("E1")
            for h in EffZ_list[1:]:
                h.Draw("E1 SAME")

            self.Canv.BuildLegend()
            self.PrintPDF(OutputName, f"{HAT}_MatchEffiVsZ_AllSamples")

        self.ClosePDF(OutputName)



    # =====================================
    def Plot_CountMap_XZ(self, Options=""):

        print("\n\n\nCountMap_XZ\n\n\n")

        OptList = Options.split(',')

        OutputName = self.OutputName + "_CountMap_XZ"
        MomentumConstraint = self.MomentumConstraint

        if "SameSide" in OptList:
            OutputName += "_SameSide"

        self.OpenPDF(OutputName)

        # HAT definitions
        HATVars = [["that", "that"], ["bhat", "bhat"]]

        # Binning (match your geometry)
        nx, xmin, xmax = 25, -1000, 1000   # X [mm]
        nz, zmin, zmax = 25, -3000, -1000  # Z [mm]

        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetPalette(ROOT.kViridis)
        ROOT.gStyle.SetNumberContours(255)

        # =====================================
        for t,HATName in enumerate(HATVars):

            
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]

            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetRightMargin(0.16)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)

                tree = Input.MultiAna.GetTree("ana")
                if not tree:
                    continue

                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVar = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVar = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVar = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVar = "truetrk_crossing_that_inip"

                # =====================================
                # Cuts (same as Match efficiency numerator)
                extraCut = (
                    f"({momVar} >= {MomentumConstraint}"
                    f" && seletrk_nsfgseg == 1 && fabs(seletrk_" + OTHERHAT + "_pullmu) <1e6"
                    f" && seletrk_proj_{OTHERHAT}{HAT}_inipos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[2] != -999"
                    f" && seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[2] != -999)"
                )

                #extraCut += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                # =====================================
                # Histogram (COUNTS)
                hCounts = ROOT.TH2D(
                    f"hCounts_{HAT}_{I}",
                    f"{Input.Title} - {HAT} counts;"
                    f"{HAT} projection inipos X [mm];"
                    f"{HAT} projection inipos Z [mm]",
                    nx, xmin, xmax,
                    nz, zmin, zmax
                )

                # ROOT wants Z:Y:X
                xexpr = f"seletrk_proj_{OTHERHAT}{HAT}_inipos[0]"
                zexpr = f"seletrk_proj_{OTHERHAT}{HAT}_inipos[2]"
                expr  = f"{zexpr}:{xexpr}"

                tree.Draw(f"{expr}>>{hCounts.GetName()}", extraCut, "goff")

                # =====================================
                # Draw
                hCounts.Draw("COLZ")

                self.PrintPDF(OutputName, f"{Input.Title}_{HAT}_CountMap_XZ")
                
                
                self.Canv.Clear()
                self.Canv.SetRightMargin(0.16)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)
                

                if HAT == 'that' :
                    # =====================================
                    # Histogram (COUNTS)
                    hCounts2 = ROOT.TH2D(
                        f"hCounts_SFG_{I}",
                        f"{Input.Title} - SFG counts;"
                        f"SFG inipos X [mm];"
                        f"SFG inipos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )
                
                if HAT == 'bhat' :
                    # =====================================
                    # Histogram (COUNTS)
                    hCounts2 = ROOT.TH2D(
                        f"hCounts_SFG_{I}",
                        f"{Input.Title} - SFG counts;"
                        f"SFG finpos X [mm];"
                        f"SFG finpos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                if HAT == 'that' :
                    # ROOT wants Z:Y:X
                    xexpr2 = f"seletrk_sfg_inipos[0]"
                    zexpr2 = f"seletrk_sfg_inipos[2]"
                
                if HAT == 'bhat' :
                    # ROOT wants Z:Y:X
                    xexpr2 = f"seletrk_sfg_finpos[0]"
                    zexpr2 = f"seletrk_sfg_finpos[2]"
                expr2  = f"{zexpr2}:{xexpr2}"

                tree.Draw(f"{expr2}>>{hCounts2.GetName()}", extraCut, "goff")

                # =====================================
                # Draw
                hCounts2.Draw("COLZ")

                self.PrintPDF(OutputName, f"{Input.Title}_SFG_CountMap_XZ")

        self.ClosePDF(OutputName)





    # =====================================
    def Plot_CountMap_Momentum(self, Options=""):

        print("\n\n\nCountMap_Momentum\n\n\n")

        OptList = Options.split(',')

        OutputName = self.OutputName + "_CountMap_Momentum"
        MomentumConstraint = self.MomentumConstraint

        if "SameSide" in OptList:
            OutputName += "_SameSide"

        self.OpenPDF(OutputName)

        # Binning (match your geometry)
        nx, xmin, xmax = 50, 1000, 2000   # P_top [MeV]
        nz, zmin, zmax = 50, -0, 3000  # P_bottom [MeV]

        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetPalette(ROOT.kViridis)
        ROOT.gStyle.SetNumberContours(255)

        # =====================================

        for I, Input in enumerate(self.Input):

            self.Canv.Clear()
            self.Canv.SetRightMargin(0.16)
            self.Canv.SetLeftMargin(0.18)
            self.Canv.SetBottomMargin(0.12)

            tree = Input.MultiAna.GetTree("ana")
            if not tree:
                continue

            # =====================================
            # Histogram (COUNTS)
            hCounts = ROOT.TH2D(
                f"hCounts_{I}",
                f"{Input.Title} - tHAT // bHAT entrance momentum populations;"
                f"TOP HAT entrance momentum [MeV];"
                f"BOTTOM HAT entrance momentum [MeV]",
                nx, xmin, xmax,
                nz, zmin, zmax
            )

            # ROOT wants Z:Y:X
            xexpr = f"seletrk_that_inip"
            zexpr = f"seletrk_bhat_inip"
            expr  = f"{zexpr}:{xexpr}"

            tree.Draw(f"{expr}>>{hCounts.GetName()}", "", "goff")

            # =====================================
            # Draw
            hCounts.GetZaxis().SetTitle("Counts")
            hCounts.Draw("COLZ")

            self.PrintPDF(OutputName, f"{Input.Title}_CountMap_Momentum")
            
                

        self.ClosePDF(OutputName)






    # =====================================
    def Plot_MatchCountMap_XZ(self, Options=""):

        print("\n\n\nMatchCountMap_XZ\n\n\n")

        OptList = Options.split(',')

        OutputName = self.OutputName + "_MatchCountMap_XZ"
        MomentumConstraint = self.MomentumConstraint

        if "SameSide" in OptList:
            OutputName += "_SameSide"

        self.OpenPDF(OutputName)

        # HAT definitions
        HATVars = [["that", "that_fin"], ["bhat", "bhat_ini"]]

        # Binning (match your geometry)
        nx, xmin, xmax = 25, -1000, 1000   # X [mm]
        nz, zmin, zmax = 25, -3000, -1000  # Z [mm]

        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetPalette(ROOT.kViridis)
        ROOT.gStyle.SetNumberContours(255)

        # =====================================
        for t,HATName in enumerate(HATVars):

            
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]

            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetRightMargin(0.16)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)

                tree = Input.MultiAna.GetTree("ana")
                if not tree:
                    continue

                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVar = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVar = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVar = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVar = "truetrk_crossing_that_inip"

                # =====================================
                # Cuts (same as Match efficiency numerator)
                extraCut = (
                    f"({momVar} >= {MomentumConstraint}"
                    f" && seletrk_nsfgseg == 1 && fabs(seletrk_" + OTHERHAT + "_pullmu) <1e6"
                    f" && seletrk_proj_{OTHERHAT}{HAT}_inipos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[2] != -999"
                    f" && seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[2] != -999"
                    f" && (sqrt(pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[1]"
                    f" - seletrk_proj_{OTHERHAT}{HAT}_inipos[1],2)"
                    f" + pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[2]"
                    f" - seletrk_proj_{OTHERHAT}{HAT}_inipos[2],2)) >= 300)"
                    f" && seletrk_proj_{OTHERHAT}{HAT}_inipos[0]"
                    f" * seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != 1e6"
                    f" && (fabs(seletrk_proj_{OTHERHAT}{HAT}_inipos[1]-402.9600)<=0.1"
                    f" || fabs(seletrk_proj_{OTHERHAT}{HAT}_inipos[1]--398.4600)<=0.1)"
                    f" && seletrk_" + HAT + '_inip != -999'
                    f" && (sqrt("
                    f"pow(seletrk_proj_{OTHERHAT}{HAT}_pos[0] - seletrk_{VAR}pos[0],2) +"
                    f"pow(seletrk_proj_{OTHERHAT}{HAT}_pos[1] - seletrk_{VAR}pos[1],2) +"
                    f"pow(seletrk_proj_{OTHERHAT}{HAT}_pos[2] - seletrk_{VAR}pos[2],2)"
                    f") <= 50)"
                    f" && fabs("
                    f"fabs(90 - acos((" 
                    f"seletrk_proj_{OTHERHAT}{HAT}_dir[0]*seletrk_{VAR}dir[0] +"
                    f"seletrk_proj_{OTHERHAT}{HAT}_dir[1]*seletrk_{VAR}dir[1] +"
                    f"seletrk_proj_{OTHERHAT}{HAT}_dir[2]*seletrk_{VAR}dir[2]"
                    f") / sqrt("
                    f"(pow(seletrk_proj_{OTHERHAT}{HAT}_dir[0],2) +"
                    f" pow(seletrk_proj_{OTHERHAT}{HAT}_dir[1],2) +"
                    f" pow(seletrk_proj_{OTHERHAT}{HAT}_dir[2],2)) *"
                    f"(pow(seletrk_{VAR}dir[0],2) +"
                    f" pow(seletrk_{VAR}dir[1],2) +"
                    f" pow(seletrk_{VAR}dir[2],2))"
                    f")) * 180/pi) - 90) < 10)"
                )

                #extraCut += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                # =====================================
                # Histogram (COUNTS)
                hCounts = ROOT.TH2D(
                    f"hCounts_{HAT}_{I}",
                    f"{Input.Title} - {HAT} matched counts;"
                    f"{HAT} projection inipos X [mm];"
                    f"{HAT} projection inipos Z [mm]",
                    nx, xmin, xmax,
                    nz, zmin, zmax
                )

                # ROOT wants Z:Y:X
                xexpr = f"seletrk_proj_{OTHERHAT}{HAT}_inipos[0]"
                zexpr = f"seletrk_proj_{OTHERHAT}{HAT}_inipos[2]"
                expr  = f"{zexpr}:{xexpr}"

                tree.Draw(f"{expr}>>{hCounts.GetName()}", extraCut, "goff")

                # =====================================
                # Draw
                hCounts.Draw("COLZ")

                self.PrintPDF(OutputName, f"{Input.Title}_{HAT}_MatchCountMap_XZ")
                
                
                self.Canv.Clear()
                self.Canv.SetRightMargin(0.16)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)
                
                if HAT == 'that':
                    # =====================================
                    # Histogram (COUNTS)
                    hCounts2 = ROOT.TH2D(
                        f"hCounts_SFG_{I}",
                        f"{Input.Title} - SFG matched counts;"
                        f"SFG inipos X [mm];"
                        f"SFG inipos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    # ROOT wants Z:Y:X
                    xexpr2 = f"seletrk_sfg_inipos[0]"
                    zexpr2 = f"seletrk_sfg_inipos[2]"

                if HAT == 'bhat':
                    # =====================================
                    # Histogram (COUNTS)
                    hCounts2 = ROOT.TH2D(
                        f"hCounts_SFG_{I}",
                        f"{Input.Title} - SFG matched counts;"
                        f"SFG finpos X [mm];"
                        f"SFG finpos Z [mm]",
                        nx, xmin, xmax,
                        nz, zmin, zmax
                    )

                    # ROOT wants Z:Y:X
                    xexpr2 = f"seletrk_sfg_finpos[0]"
                    zexpr2 = f"seletrk_sfg_finpos[2]"
                    
                expr2  = f"{zexpr2}:{xexpr2}"

                tree.Draw(f"{expr2}>>{hCounts2.GetName()}", extraCut, "goff")

                # =====================================
                # Draw
                hCounts2.Draw("COLZ")

                self.PrintPDF(OutputName, f"{Input.Title}_SFG_MatchCountMap_XZ")
                

        self.ClosePDF(OutputName)




    # =====================================
    def Plot_MatchEffiVsLength(self, Options = ""):
        
        
        print('\n\n\nMatchEffiVsLength\n\n\n')
        OptList = Options.split(',')
        # Open the pdf file
        OutputName = self.OutputName + '_MatchEffiVsLength'
        MomentumConstraint = self.MomentumConstraint
        if "SameSide" in OptList:
            OutputName = OutputName + '_SameSide'
        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"],["bhat", "bhat_ini"]]

        ################################o###
        for b,Bin in enumerate([5,1]):
            self.Canv.Clear()
            self.Canv.SetGrid()
            MinY = 0.5
            if b == 1:
                self.Canv.Divide(2,2)
                MinY = 0.5
            for t,HATName in enumerate(HATVars):
                if b == 1:
                    self.Canv.cd(t+1)
                extraCut = ""
                for I,Input in enumerate(self.Input):
                    
                    
                    # First plot
                    # Special treatment for first plot
                    if not I:
                        Superpose = ""
                    else:
                        Superpose = "same"
                    HAT = HATName[0]
                    OTHERHAT = HATVars[t-1][0]
                    VAR = HATName[1]
                    
                    if "MC_Boff" not in Input.Title:
                        if HAT == 'that':
                            momVar = "seletrk_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "seletrk_that_inip"
                    else:
                        if HAT == 'that':
                            momVar = "truetrk_crossing_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "truetrk_crossing_that_inip"
                    
                    if "MC_Boff" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"


                    #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inip != -999'
                        
                        ' && seletrk_proj_' + OTHERHAT + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0] < 50 && seletrk_proj_' + OTHERHAT + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2] < 100)'
                        
                        )
                    

                    
                    self.Draw.DrawEff(
                        Input.MultiAna,
                        'sqrt('
                        '         (pow(seletrk_proj_' + OTHERHAT + HAT + '_finpos[0]-seletrk_proj_' + OTHERHAT + HAT + '_inipos[0],2) +'
                        '          pow(seletrk_proj_' + OTHERHAT + HAT + '_finpos[1]-seletrk_proj_' + OTHERHAT + HAT + '_inipos[1],2))'
                        ')',
                        Bin, 0, 1000,
                        extraCutNum,
                        extraCutDenom,
                        Superpose,
                        'PUR',
                        Input.Title
                    )
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +" efficiency;" + HAT + " expected length [mm]")
                        HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.0,1.002)
                    if b == 1:
                        Effi = "Efficiency"
                        if "SameSide" in OptList:
                            Effi = Effi+" SameSide"
                        RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                        Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                        x = ctypes.c_double(0)
                        y = ctypes.c_double(0)
                        Plot.GetPoint(0, x, y)
                        yLow = Plot.GetErrorYlow(0)
                        yHigh = Plot.GetErrorYhigh(0)
                        Results = "(%3.3f +%3.3f-%3.3f)%%" %((y.value*100.0),(yHigh*100.0),(yLow*100.0))
                        print(RetText+" = "+Results)
                        
                        tree = Input.MultiAna.GetTree("ana")  # or getattr(Input.MultiAna, tree_name)
                        print("\n\nTree:", tree)
                        print("Total:", tree.GetEntries())        
                        print("Denominator:", tree.GetEntries(extraCutDenom))
                        print("Numerator:", tree.GetEntries(extraCutNum),'\n\n')
                
                HATvsMomEffi.GetHistogram().GetXaxis().SetRangeUser(0, 1000)
                HATvsMomEffi.GetHistogram().GetXaxis().SetNdivisions(505)
                if b == 0:
                    self.PrintPDF(OutputName, HAT+'MatchEffiVsLength')
                    
                if b == 1:
                    self.PrintPDF(OutputName, HAT+'MatchEffiVsLength')
                
        self.ClosePDF(OutputName)
        
        





    def Plot_histosVsLength(self, Options=""):

        print("\n\n\nhistosVsLength\n\n\n")

        OptList = Options.split(',')
        OutputName = self.OutputName + "_histosVsLength"
        MomentumConstraint = self.MomentumConstraint

        if "SameSide" in OptList:
            OutputName += "_SameSide"

        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"], ["bhat", "bhat_ini"]]

        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)   # default is ~0.10
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)

        for t,HATName in enumerate(HATVars):

            
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]

            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetGrid()


                tree = Input.MultiAna.GetTree("ana")

                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVar = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVar = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVar = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVar = "truetrk_crossing_that_inip"
                
                if "MC_Boff" not in Input.Title:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                else:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                extraCutNum = extraCutDenom + "&&"  + (
                    '(seletrk_' + HAT + '_inip != -999'
                    
                    ')'
                )

                # ==============================
                # Variable
                # ==============================
                var = (
                    f"sqrt("
                    f" pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[0]-seletrk_proj_{OTHERHAT}{HAT}_inipos[0],2)+"
                    f" pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[1]-seletrk_proj_{OTHERHAT}{HAT}_inipos[1],2)+"
                    f" pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[2]-seletrk_proj_{OTHERHAT}{HAT}_inipos[2],2)"
                    f")"
                )

                # ==============================
                # Histograms
                # ==============================
                hDen = ROOT.TH1F(
                    f"hDen_{Input.Title}_{HAT}_{I}",
                    "",
                    5, 0, 1000
                )

                hNum = ROOT.TH1F(
                    f"hNum_{Input.Title}_{HAT}_{I}",
                    "",
                    5, 0, 1000
                )

                hDen.Sumw2()
                hNum.Sumw2()

                tree.Project(hDen.GetName(), var, extraCutDenom)
                tree.Project(hNum.GetName(), var, extraCutNum)

                # ==============================
                # Style
                # ==============================
                hDen.SetLineColor(ROOT.kGray+2)
                hDen.SetFillColor(ROOT.kGray)
                hDen.SetFillStyle(1001)
                hDen.SetLineWidth(1)
                hDen.SetStats(0)
                hNum.SetStats(0)

                hNum.SetLineColor(ROOT.kRed)
                hNum.SetLineWidth(2)
                hNum.SetFillStyle(0)   # no fill (step only)
                


                hDen.SetTitle(
                    f"{HAT} {Input.Title};"
                    f"{HAT} expected length [mm];Entries"
                )
                
                hDen.Draw("HIST")
                hNum.Draw("HIST SAME")

                
                
                leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                
                leg.SetTextSize(0.03)

                leg.AddEntry(hDen, "Denominator population", "f")
                leg.AddEntry(hNum, "Numerator population", "l")

                leg.Draw()  
                self.PrintPDF(OutputName, HAT + "_histosVsLength")

        self.ClosePDF(OutputName)



    def Plot_MatchhistosVsLength(self, Options=""):

        print("\n\n\nMatchhistosVsLength\n\n\n")

        OptList = Options.split(',')
        OutputName = self.OutputName + "_MatchhistosVsLength"
        MomentumConstraint = self.MomentumConstraint

        if "SameSide" in OptList:
            OutputName += "_SameSide"

        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"], ["bhat", "bhat_ini"]]

        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)   # default is ~0.10
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)

        for t,HATName in enumerate(HATVars):

            
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]

            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetGrid()


                tree = Input.MultiAna.GetTree("ana")

                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVar = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVar = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVar = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVar = "truetrk_crossing_that_inip"
                
                if "MC_Boff" not in Input.Title:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                else:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                extraCutNum = extraCutDenom + "&&"  + (
                    '(seletrk_' + HAT + '_inip != -999'
                    
                    ' && seletrk_proj_' + OTHERHAT + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0] < 50 && seletrk_proj_' + OTHERHAT + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2] < 100)'

                    
                )

                # ==============================
                # Variable
                # ==============================
                var = (
                    f"sqrt("
                    f" pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[0]-seletrk_proj_{OTHERHAT}{HAT}_inipos[0],2)+"
                    f" pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[1]-seletrk_proj_{OTHERHAT}{HAT}_inipos[1],2)"
                    f")"
                )

                # ==============================
                # Histograms
                # ==============================
                hDen = ROOT.TH1F(
                    f"hDen_{Input.Title}_{HAT}_{I}",
                    "",
                    5, 0, 1000
                )

                hNum = ROOT.TH1F(
                    f"hNum_{Input.Title}_{HAT}_{I}",
                    "",
                    5, 0, 1000
                )

                hDen.Sumw2()
                hNum.Sumw2()

                tree.Project(hDen.GetName(), var, extraCutDenom)
                tree.Project(hNum.GetName(), var, extraCutNum)

                # ==============================
                # Style
                # ==============================
                hDen.SetLineColor(ROOT.kGray+2)
                hDen.SetFillColor(ROOT.kGray)
                hDen.SetFillStyle(1001)
                hDen.SetLineWidth(1)
                hDen.SetStats(0)
                hNum.SetStats(0)

                hNum.SetLineColor(ROOT.kRed)
                hNum.SetLineWidth(2)
                hNum.SetFillStyle(0)   # no fill (step only)
                


                hDen.SetTitle(
                    f"{HAT} {Input.Title};"
                    f"Matched {HAT} expected length [mm];Entries"
                )
                
                hDen.Draw("HIST")
                hNum.Draw("HIST SAME")

                leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                
                leg.SetTextSize(0.03)

                leg.AddEntry(hDen, "Denominator population", "f")
                leg.AddEntry(hNum, "Numerator population", "l")

                leg.Draw()                
                
                
                self.PrintPDF(OutputName, HAT + "_MatchhistosVsLength")

        self.ClosePDF(OutputName)





    def Plot_histosVsMomemntum(self, Options=""):

        print("\n\n\nhistosVsMomentum\n\n\n")

        OptList = Options.split(',')
        OutputName = self.OutputName + "_histosVsMomentum"
        MomentumConstraint = self.MomentumConstraint

        if "SameSide" in OptList:
            OutputName += "_SameSide"

        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"], ["bhat", "bhat_ini"]]

        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)   # default is ~0.10
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)

        for t,HATName in enumerate(HATVars):

            
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]

            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetGrid()


                tree = Input.MultiAna.GetTree("ana")

                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVar = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVar = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVar = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVar = "truetrk_crossing_that_inip"
                
                if "MC_Boff" not in Input.Title:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                else:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                extraCutNum = extraCutDenom + "&&"  + (
                    '(seletrk_' + HAT + '_inip != -999'
                    
                    ')'
                )

                # ==============================
                # Variable
                # ==============================
                if HAT == 'that':
                    var = "seletrk_that_inip"
                if HAT == 'bhat':
                    var = "seletrk_bhat_inip"

                # ==============================
                # Histograms
                # ==============================
                hDen = ROOT.TH1F(
                    f"hDen_{Input.Title}_{HAT}_{I}",
                    "",
                    10, MomentumConstraint-200, 6000.+200
                )

                hNum = ROOT.TH1F(
                    f"hNum_{Input.Title}_{HAT}_{I}",
                    "",
                    10, MomentumConstraint-200, 6000.+200
                )

                hDen.Sumw2()
                hNum.Sumw2()

                tree.Project(hDen.GetName(), var, extraCutDenom)
                tree.Project(hNum.GetName(), var, extraCutNum)

                # ==============================
                # Style
                # ==============================
                hDen.SetLineColor(ROOT.kGray+2)
                hDen.SetFillColor(ROOT.kGray)
                hDen.SetFillStyle(1001)
                hDen.SetLineWidth(1)
                hDen.SetStats(0)
                hNum.SetStats(0)

                hNum.SetLineColor(ROOT.kRed)
                hNum.SetLineWidth(2)
                hNum.SetFillStyle(0)   # no fill (step only)


                hDen.SetTitle(
                    f"{HAT} {Input.Title};"
                    f"{HAT} entrance Momentum [MeV];Entries"
                )
                
                hDen.Draw("HIST")
                hNum.Draw("HIST SAME")

                
                
                leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                
                leg.SetTextSize(0.03)

                leg.AddEntry(hDen, "Denominator population", "f")
                leg.AddEntry(hNum, "Numerator population", "l")

                leg.Draw()  
                self.PrintPDF(OutputName, HAT + "_histosVsMomentum")

        self.ClosePDF(OutputName)



    def Plot_MatchhistosVsMomentum(self, Options=""):

        print("\n\n\nMatchhistosVsMomentum\n\n\n")

        OptList = Options.split(',')
        OutputName = self.OutputName + "_MatchhistosVsMomentum"
        MomentumConstraint = self.MomentumConstraint

        if "SameSide" in OptList:
            OutputName += "_SameSide"

        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"], ["bhat", "bhat_ini"]]

        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)   # default is ~0.10
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)

        for t,HATName in enumerate(HATVars):

            
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]
            VAR = HATName[1]

            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetGrid()


                tree = Input.MultiAna.GetTree("ana")

                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVar = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVar = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVar = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVar = "truetrk_crossing_that_inip"
                
                if "MC_Boff" not in Input.Title:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                else:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                extraCutNum = extraCutDenom + "&&"  + (
                    '(seletrk_' + HAT + '_inip != -999'
                    
                    ' && seletrk_proj_' + OTHERHAT + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0] < 50 && seletrk_proj_' + OTHERHAT + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2] < 100)'

                    
                )

                # ==============================
                # Variable
                # ==============================
                if HAT == 'that':
                    var = "seletrk_that_inip"
                if HAT == 'bhat':
                    var = "seletrk_bhat_inip"

                # ==============================
                # Histograms
                # ==============================
                hDen = ROOT.TH1F(
                    f"hDen_{Input.Title}_{HAT}_{I}",
                    "",
                    10, MomentumConstraint-200, 6000.+200
                )

                hNum = ROOT.TH1F(
                    f"hNum_{Input.Title}_{HAT}_{I}",
                    "",
                    10, MomentumConstraint-200, 6000.+200
                )

                hDen.Sumw2()
                hNum.Sumw2()

                tree.Project(hDen.GetName(), var, extraCutDenom)
                tree.Project(hNum.GetName(), var, extraCutNum)

                # ==============================
                # Style
                # ==============================
                hDen.SetLineColor(ROOT.kGray+2)
                hDen.SetFillColor(ROOT.kGray)
                hDen.SetFillStyle(1001)
                hDen.SetLineWidth(1)
                hDen.SetStats(0)
                hNum.SetStats(0)

                hNum.SetLineColor(ROOT.kRed)
                hNum.SetLineWidth(2)
                hNum.SetFillStyle(0)   # no fill (step only)
                

                hDen.SetTitle(
                    f"{HAT} {Input.Title};"
                    f"Matched tHAT entrance Momentum [MeV];Entries"
                )
                
                hDen.Draw("HIST")
                hNum.Draw("HIST SAME")

                
                
                leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                
                leg.SetTextSize(0.03)

                leg.AddEntry(hDen, "Denominator population", "f")
                leg.AddEntry(hNum, "Numerator population", "l")

                leg.Draw()  
                self.PrintPDF(OutputName, HAT + "_MatchhistosVsMomentum")

        self.ClosePDF(OutputName)




    # =====================================
    def Plot_histosVsPosition(self, Options = ""):
        
        print('\n\n\nhistosVsPosition\n\n\n')
        OptList = Options.split(',')
        # Open the pdf file
        OutputName = self.OutputName + '_histosVsPosition'
        MomentumConstraint = self.MomentumConstraint
        if "SameSide" in OptList:
            OutputName = OutputName + '_SameSide'
        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"],["bhat", "bhat_ini"]]
        
        minpos = [-1000, -1200, -3000]
        maxpos = [1000, 1200, -1000]

        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)   # default is ~0.10
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)

        for t,HATName in enumerate(HATVars):
            
            for index,pos in enumerate(['X','Y','Z']):
            
            
                for I,Input in enumerate(self.Input):
                    
                    self.Canv.Clear()
                    self.Canv.SetGrid()


                    tree = Input.MultiAna.GetTree("ana")
                
                    # First plot
                    # Special treatment for first plot
                    if not I:
                        Superpose = ""
                    else:
                        Superpose = "same"
                    HAT = HATName[0]
                    OTHERHAT = HATVars[t-1][0]
                    VAR = HATName[1]

                    if "MC_Boff" not in Input.Title:
                        if HAT == 'that':
                            momVar = "seletrk_bhat_inip"
                            MomentumConstraint = self.MomentumConstraint
                        if HAT == 'bhat':
                            momVar = "seletrk_that_inip"
                            MomentumConstraint = self.MomentumConstraint + 200
                    else:
                        if HAT == 'that':
                            momVar = "truetrk_crossing_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "truetrk_crossing_that_inip"

                    if "MC_Boff" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"


                    #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inip != -999'
                        
                        ')'
                        )


                    # ==============================
                    # Variable
                    # ==============================
                    var = (
                        f"seletrk_proj_{OTHERHAT}{HAT}_inipos[{index}]"
                    )

                    # ==============================
                    # Histograms
                    # ==============================
                    hDen = ROOT.TH1F(
                        f"hDen_{Input.Title}_{HAT}_{I}",
                        "",
                        25, minpos[index], maxpos[index]
                    )

                    hNum = ROOT.TH1F(
                        f"hNum_{Input.Title}_{HAT}_{I}",
                        "",
                        25, minpos[index], maxpos[index]
                    )

                    hDen.Sumw2()
                    hNum.Sumw2()

                    tree.Project(hDen.GetName(), var, extraCutDenom)
                    tree.Project(hNum.GetName(), var, extraCutNum)

                    # ==============================
                    # Style
                    # ==============================
                    hDen.SetLineColor(ROOT.kGray+2)
                    hDen.SetFillColor(ROOT.kGray)
                    hDen.SetFillStyle(1001)
                    hDen.SetLineWidth(1)
                    hDen.SetStats(0)
                    hNum.SetStats(0)
                    

                    hNum.SetLineColor(ROOT.kRed)
                    hNum.SetLineWidth(2)
                    hNum.SetFillStyle(0)   # no fill (step only)


                    hDen.SetTitle(
                        f"{HAT} {Input.Title};"
                        f"{HAT} Projection entrance {pos} [mm];Entries"
                    )
                    
                    hDen.Draw("HIST")
                    hNum.Draw("HIST SAME")

                    
                    
                    leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                    
                    leg.SetTextSize(0.03)

                    leg.AddEntry(hDen, "Denominator population", "f")
                    leg.AddEntry(hNum, "Numerator population", "l")

                    leg.Draw()  
                    self.PrintPDF(OutputName, HAT + "_histosVsPos")
                    


                    # ==============================
                    # Variable
                    # ==============================
                    if HAT == 'that':
                        var = (
                            f"seletrk_sfg_inipos[{index}]"
                        )
                    if HAT == 'bhat':
                        var = (
                            f"seletrk_sfg_finpos[{index}]"
                        )

                    # ==============================
                    # Histograms
                    # ==============================
                    hDen = ROOT.TH1F(
                        f"hDen_{Input.Title}_{HAT}_{I}",
                        "",
                        25, minpos[index], maxpos[index]
                    )

                    hNum = ROOT.TH1F(
                        f"hNum_{Input.Title}_{HAT}_{I}",
                        "",
                        25, minpos[index], maxpos[index]
                    )

                    hDen.Sumw2()
                    hNum.Sumw2()

                    tree.Project(hDen.GetName(), var, extraCutDenom)
                    tree.Project(hNum.GetName(), var, extraCutNum)

                    # ==============================
                    # Style
                    # ==============================
                    hDen.SetLineColor(ROOT.kGray+2)
                    hDen.SetFillColor(ROOT.kGray)
                    hDen.SetFillStyle(1001)
                    hDen.SetLineWidth(1)
                    hDen.SetStats(0)
                    hNum.SetStats(0)
                    

                    hNum.SetLineColor(ROOT.kRed)
                    hNum.SetLineWidth(2)
                    hNum.SetFillStyle(0)   # no fill (step only)


                    hDen.SetTitle(
                        f"{HAT} {Input.Title};"
                        f"{HAT} / SFG associated {pos} [mm];Entries"
                    )
                    
                    hDen.Draw("HIST")
                    hNum.Draw("HIST SAME")

                    
                    
                    leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                    
                    leg.SetTextSize(0.03)

                    leg.AddEntry(hDen, "Denominator population", "f")
                    leg.AddEntry(hNum, "Numerator population", "l")

                    leg.Draw()  
                    self.PrintPDF(OutputName, HAT + "_histosVsPos")

        self.ClosePDF(OutputName)



    # =====================================
    def Plot_MatchhistosVsPosition(self, Options = ""):
        
        print('\n\n\nMatchhistosVsPosition\n\n\n')
        OptList = Options.split(',')
        # Open the pdf file
        OutputName = self.OutputName + '_MatchhistosVsPosition'
        MomentumConstraint = self.MomentumConstraint
        if "SameSide" in OptList:
            OutputName = OutputName + '_SameSide'
        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"],["bhat", "bhat_ini"]]
        
        minpos = [-1000, -1200, -3000]
        maxpos = [1000, 1200, -1000]

        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)   # default is ~0.10
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)

        for t,HATName in enumerate(HATVars):
            
            for index,pos in enumerate(['X','Y','Z']):
            
            
                for I,Input in enumerate(self.Input):
                    
                    self.Canv.Clear()
                    self.Canv.SetGrid()


                    tree = Input.MultiAna.GetTree("ana")
                
                    # First plot
                    # Special treatment for first plot
                    if not I:
                        Superpose = ""
                    else:
                        Superpose = "same"
                    HAT = HATName[0]
                    OTHERHAT = HATVars[t-1][0]
                    VAR = HATName[1]

                    if "MC_Boff" not in Input.Title:
                        if HAT == 'that':
                            momVar = "seletrk_bhat_inip"
                            MomentumConstraint = self.MomentumConstraint
                        if HAT == 'bhat':
                            momVar = "seletrk_that_inip"
                            MomentumConstraint = self.MomentumConstraint + 200
                    else:
                        if HAT == 'that':
                            momVar = "truetrk_crossing_bhat_inip"
                        if HAT == 'bhat':
                            momVar = "truetrk_crossing_that_inip"

                    if "MC_Boff" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && 6000 >= ' + momVar + ' && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[0] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[1] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] != -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [0]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos [1]!= -999 && seletrk_proj_' + OTHERHAT + HAT + '_finpos[2] != -999' + "&& (sqrt(pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[1]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[1],2) + pow(seletrk_proj_" + OTHERHAT +HAT + "_finpos[2]-seletrk_proj_" + OTHERHAT +HAT + "_inipos[2],2)) >= 300) && seletrk_proj_" + OTHERHAT +HAT + "_inipos[0] * seletrk_proj_" + OTHERHAT +HAT + "_finpos[0] != 1e6) && (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"


                    #extraCutDenom += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inip != -999'
                        
                        ')'
                        )


                    # ==============================
                    # Variable
                    # ==============================
                    var = (
                        f"seletrk_proj_{OTHERHAT}{HAT}_inipos[{index}]"
                    )

                    # ==============================
                    # Histograms
                    # ==============================
                    hDen = ROOT.TH1F(
                        f"hDen_{Input.Title}_{HAT}_{I}",
                        "",
                        25, minpos[index], maxpos[index]
                    )

                    hNum = ROOT.TH1F(
                        f"hNum_{Input.Title}_{HAT}_{I}",
                        "",
                        25, minpos[index], maxpos[index]
                    )

                    hDen.Sumw2()
                    hNum.Sumw2()

                    tree.Project(hDen.GetName(), var, extraCutDenom)
                    tree.Project(hNum.GetName(), var, extraCutNum)

                    # ==============================
                    # Style
                    # ==============================
                    hDen.SetLineColor(ROOT.kGray+2)
                    hDen.SetFillColor(ROOT.kGray)
                    hDen.SetFillStyle(1001)
                    hDen.SetLineWidth(1)
                    hDen.SetStats(0)
                    hNum.SetStats(0)

                    hNum.SetLineColor(ROOT.kRed)
                    hNum.SetLineWidth(2)
                    hNum.SetFillStyle(0)   # no fill (step only)


                    hDen.SetTitle(
                        f"{HAT} {Input.Title};"
                        f"Matched {HAT} Projection entrance {pos} [mm];Entries"
                    )
                    
                    hDen.Draw("HIST")
                    hNum.Draw("HIST SAME")

                    
                    
                    leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                    
                    leg.SetTextSize(0.03)

                    leg.AddEntry(hDen, "Denominator population", "f")
                    leg.AddEntry(hNum, "Numerator population", "l")

                    leg.Draw()  
                    self.PrintPDF(OutputName, HAT + "_MatchhistosVsPos")
                    
                    
                                        # ==============================
                    # Variable
                    # ==============================
                    if HAT == 'that':
                        var = (
                            f"seletrk_sfg_inipos[{index}]"
                        )
                    if HAT == 'bhat':
                        var = (
                            f"seletrk_sfg_finpos[{index}]"
                        )

                    # ==============================
                    # Histograms
                    # ==============================
                    hDen = ROOT.TH1F(
                        f"hDen_{Input.Title}_{HAT}_{I}",
                        "",
                        25, minpos[index], maxpos[index]
                    )

                    hNum = ROOT.TH1F(
                        f"hNum_{Input.Title}_{HAT}_{I}",
                        "",
                        25, minpos[index], maxpos[index]
                    )

                    hDen.Sumw2()
                    hNum.Sumw2()

                    tree.Project(hDen.GetName(), var, extraCutDenom)
                    tree.Project(hNum.GetName(), var, extraCutNum)

                    # ==============================
                    # Style
                    # ==============================
                    hDen.SetLineColor(ROOT.kGray+2)
                    hDen.SetFillColor(ROOT.kGray)
                    hDen.SetFillStyle(1001)
                    hDen.SetLineWidth(1)
                    hDen.SetStats(0)
                    hNum.SetStats(0)
                    

                    hNum.SetLineColor(ROOT.kRed)
                    hNum.SetLineWidth(2)
                    hNum.SetFillStyle(0)   # no fill (step only)


                    hDen.SetTitle(
                        f"{HAT} {Input.Title};"
                        f"{HAT} / SFG associated {pos} [mm];Entries"
                    )
                    
                    hDen.Draw("HIST")
                    hNum.Draw("HIST SAME")

                    
                    
                    leg = ROOT.TLegend(0.6, 0.75, 0.88, 0.88)
                    
                    leg.SetTextSize(0.03)

                    leg.AddEntry(hDen, "Denominator population", "f")
                    leg.AddEntry(hNum, "Numerator population", "l")

                    leg.Draw()  
                    self.PrintPDF(OutputName, HAT + "_MatchhistosVsPos")

                    
                    
                

        self.ClosePDF(OutputName)









    def Draw_MultiHistos(self, Var, Title, Legend, NbinX, Xmin, XMax, CutPerInput, VarPerInput):
        """
        Draws a histogram of Var for all inputs overlayed on the same plot.
        VarPerInput allows different variable names per input (needed for momentum).
        CutPerInput contains the cut string for each input.
        """
        Histos = []
        FixStyle()

        for I, Input in enumerate(self.Input):
            VarI = VarPerInput[I]
            Cut = CutPerInput[I]
            self.Draw.Draw(Input.MultiAna, VarI, NbinX, Xmin, XMax, "all", Cut)
            H = self.Draw.GetLastHisto()
            if not H:
                print(f"Warning: No histogram for {VarI} in {Input.Title} (Cut={Cut})")
                continue

            H.SetMarkerColor(I+1)
            H.SetLineColor(I+1)
            H.SetMarkerStyle(20 + I)
            H.SetStats(0)
            Histos.append(H)

        if not Histos:
            print(f"No histograms to draw for {Var}")
            return

        # Compute maximum Y for scaling
        MaxY = max(H.GetMaximum() for H in Histos)

        for h, H in enumerate(Histos):
            H.GetXaxis().SetTitle(Title)
            H.GetYaxis().SetTitle("Counts")
            if h == 0:
                H.Draw("hist")
            else:
                H.Draw("hist same")

            # Compute mean/RMS manually for legend
            try:
                first_bin = 1
                last_bin = H.GetNbinsX()
                bin_contents = []
                for b in range(first_bin, last_bin + 1):
                    content = H.GetBinContent(b)
                    center  = H.GetBinCenter(b)
                    bin_contents.extend([center] * int(content))
                mean = np.mean(bin_contents) if bin_contents else 0
                rms  = np.std(bin_contents) if bin_contents else 0
                Legend.AddEntry(H, f"{self.Input[h].Title} (#mu={mean:.3f}, #sigma={rms:.3f})", "l")
            except:
                Legend.AddEntry(H, self.Input[h].Title, "l")

        Histos[0].GetYaxis().SetRangeUser(0, 1.1 * MaxY)
        Legend.Draw()



    def Plot_TrackProperties(self):
        """
        Plots momentum, X, Y, Z for each HAT (that, bhat), overlaying all inputs.
        Handles MC/data differences in momentum branch.
        """
        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)
        self.Canv.SetGrid()

        OutputName = self.OutputName + "_TrackProperties"
        MomentumConstraint = self.MomentumConstraint
        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"], ["bhat", "bhat_ini"]]

        for t,HATName in enumerate(HATVars):
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]

            # Prepare per-input momentum variable for cuts

            VarMomentumPerInput = []
            for Input in self.Input:
                
                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVarName = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVarName = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVarName = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVarName = "truetrk_crossing_that_inip"
                
                VarMomentumPerInput.append(momVarName)

            # Prepare per-input cuts
            CutPerInput = []
            for I, Input in enumerate(self.Input):
                momVar = VarMomentumPerInput[I]
                if "MC_Boff" not in Input.Title:
                    cut = (
                        f'({momVar} >= {MomentumConstraint} && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 '
                        f'&& seletrk_proj_{OTHERHAT}{HAT}_inipos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[2] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[2] != -999'
                        f'&& (sqrt(pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[1]-seletrk_proj_{OTHERHAT}{HAT}_inipos[1],2) '
                        f'+ pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[2]-seletrk_proj_{OTHERHAT}{HAT}_inipos[2],2)) >= 300) '
                        f'&& seletrk_proj_{OTHERHAT}{HAT}_inipos[0] * seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != 1e6)'
                        f"&& (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    )
                else:
                    cut = (
                        f'({momVar} >= {MomentumConstraint} && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 '
                        f'&& seletrk_proj_{OTHERHAT}{HAT}_inipos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[2] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[2] != -999'
                        f'&& (sqrt(pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[1]-seletrk_proj_{OTHERHAT}{HAT}_inipos[1],2) '
                        f'+ pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[2]-seletrk_proj_{OTHERHAT}{HAT}_inipos[2],2)) >= 300) '
                        f'&& seletrk_proj_{OTHERHAT}{HAT}_inipos[0] * seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != 1e6)'
                        f"&& (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"

                    )
                    
                #cut += '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'                    
                    
                CutPerInput.append(cut)

            # Variables to plot for this HAT
            if HAT == 'that':
                # Variables to plot for this HAT
                VarsToPlot = [
                    # Coordinates (same variable for all inputs)
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[0]', f'{HAT} Projection entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[1]', f'{HAT} Projection entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[2]', f'{HAT} Projection entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),
                    
                    VarPlotHandler(f'seletrk_{HAT}_inipos[0]', f'{HAT} Detected entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[1]', f'{HAT} Detected entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[2]', f'{HAT} Detected entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler(f'seletrk_{HAT}_finpos[0]', f'{HAT} Detected exit X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[1]', f'{HAT} Detected exit Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[2]', f'{HAT} Detected exit Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),


                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[0],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[2],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[0],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane XY [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[2],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane YZ [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),                 # Momentum (special per input)

                    VarPlotHandler(f'180 / pi * atan2(seletrk_proj_{OTHERHAT}{HAT}_dir[0],seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(seletrk_proj_{OTHERHAT}{HAT}_dir[2],seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler("momentum", f'{HAT} momentum [MeV/c]', 'Momentum', [101, MomentumConstraint-100, 6000.], [0.65,0.65,0.9,0.9])
                ]
                
            if HAT == 'bhat':
                # Variables to plot for this HAT
                VarsToPlot = [
                    # Coordinates (same variable for all inputs)
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[0]', f'{HAT} Projection entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[1]', f'{HAT} Projection entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[2]', f'{HAT} Projection entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),
                    
                    VarPlotHandler(f'seletrk_{HAT}_inipos[0]', f'{HAT} Detected entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[1]', f'{HAT} Detected entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[2]', f'{HAT} Detected entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler(f'seletrk_{HAT}_finpos[0]', f'{HAT} Detected exit X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[1]', f'{HAT} Detected exit Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[2]', f'{HAT} Detected exit Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),


                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[0],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[2],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[0],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane XY [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[2],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane YZ [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),                 # Momentum (special per input)

                    VarPlotHandler(f'180 / pi * atan2(-seletrk_proj_{OTHERHAT}{HAT}_dir[0],-seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_proj_{OTHERHAT}{HAT}_dir[2],-seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler("momentum", f'{HAT} momentum [MeV/c]', 'Momentum', [101, MomentumConstraint-100, 6000.], [0.65,0.65,0.9,0.9])
                ]

            for Plt in VarsToPlot:
                self.Canv.Clear()

                # Legend
                nEntries = len(self.Input)
                lineH = 0.04
                y2 = 0.95
                y1 = y2 - nEntries * lineH
                Leg = TLegend(0.45, y1, 0.74, y2)
                Leg.SetTextSize(0.02)

                # Determine VarPerInput
                if "momentum" in Plt.Var:
                    VarPerInput = VarMomentumPerInput
                else:
                    VarPerInput = [Plt.Var for _ in self.Input]  # same for all inputs

                # Draw overlayed histograms
                self.Draw_MultiHistos(Plt.Var, Plt.Title, Leg,
                                    Plt.BinDef[0], Plt.BinDef[1], Plt.BinDef[2],
                                    CutPerInput, VarPerInput)

                self.PrintPDF(OutputName, Plt.Page)

        self.ClosePDF(OutputName)
        
        
        
    def Plot_TrackProperties_raw(self):
        """
        Plots momentum, X, Y, Z for each HAT (that, bhat), overlaying all inputs.
        Handles MC/data differences in momentum branch.
        """
        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)
        self.Canv.SetGrid()

        OutputName = self.OutputName + "_TrackPropertiesRaw"
        MomentumConstraint = self.MomentumConstraint
        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"], ["bhat", "bhat_ini"]]

        for t,HATName in enumerate(HATVars):
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]

            # Prepare per-input momentum variable for cuts

            VarMomentumPerInput = []
            for Input in self.Input:
                
                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVarName = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVarName = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVarName = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVarName = "truetrk_crossing_that_inip"
                
                VarMomentumPerInput.append(momVarName)

            CutPerInput = []
            for I, Input in enumerate(self.Input):
                cut = "seletrk_" + HAT + "_inip!=-999"

                CutPerInput.append(cut)
                
            # Variables to plot for this HAT
            if HAT == 'that':
                # Variables to plot for this HAT
                VarsToPlot = [
                    # Coordinates (same variable for all inputs)
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[0]', f'{HAT} Projection entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[1]', f'{HAT} Projection entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[2]', f'{HAT} Projection entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),
                    
                    VarPlotHandler(f'seletrk_{HAT}_inipos[0]', f'{HAT} Detected entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[1]', f'{HAT} Detected entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[2]', f'{HAT} Detected entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler(f'seletrk_{HAT}_finpos[0]', f'{HAT} Detected exit X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[1]', f'{HAT} Detected exit Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[2]', f'{HAT} Detected exit Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),


                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[0],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[2],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[0],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane XY [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[2],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane YZ [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),                 # Momentum (special per input)

                    VarPlotHandler(f'180 / pi * atan2(seletrk_proj_{OTHERHAT}{HAT}_dir[0],seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(seletrk_proj_{OTHERHAT}{HAT}_dir[2],seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler("momentum", f'{HAT} momentum [MeV/c]', 'Momentum', [101, MomentumConstraint-100, 6000.], [0.65,0.65,0.9,0.9])
                ]
                
            if HAT == 'bhat':
                # Variables to plot for this HAT
                VarsToPlot = [
                    # Coordinates (same variable for all inputs)
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[0]', f'{HAT} Projection entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[1]', f'{HAT} Projection entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[2]', f'{HAT} Projection entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),
                    
                    VarPlotHandler(f'seletrk_{HAT}_inipos[0]', f'{HAT} Detected entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[1]', f'{HAT} Detected entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[2]', f'{HAT} Detected entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler(f'seletrk_{HAT}_finpos[0]', f'{HAT} Detected exit X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[1]', f'{HAT} Detected exit Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[2]', f'{HAT} Detected exit Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),


                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[0],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[2],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[0],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane XY [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[2],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane YZ [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),                 # Momentum (special per input)

                    VarPlotHandler(f'180 / pi * atan2(-seletrk_proj_{OTHERHAT}{HAT}_dir[0],-seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_proj_{OTHERHAT}{HAT}_dir[2],-seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler("momentum", f'{HAT} momentum [MeV/c]', 'Momentum', [101, MomentumConstraint-100, 6000.], [0.65,0.65,0.9,0.9])
                ]

            for Plt in VarsToPlot:
                self.Canv.Clear()

                # Legend
                nEntries = len(self.Input)
                lineH = 0.04
                y2 = 0.95
                y1 = y2 - nEntries * lineH
                Leg = TLegend(0.45, y1, 0.74, y2)
                Leg.SetTextSize(0.02)

                # Determine VarPerInput
                if "momentum" in Plt.Var:
                    VarPerInput = VarMomentumPerInput
                else:
                    VarPerInput = [Plt.Var for _ in self.Input]  # same for all inputs

                # Draw overlayed histograms
                self.Draw_MultiHistos(Plt.Var, Plt.Title, Leg,
                                    Plt.BinDef[0], Plt.BinDef[1], Plt.BinDef[2],
                                    CutPerInput, VarPerInput)

                self.PrintPDF(OutputName, Plt.Page)

        self.ClosePDF(OutputName)



    def Plot_TrackProperties_cleaned(self):
        """
        Plots momentum, X, Y, Z for each HAT (that, bhat), overlaying all inputs.
        Handles MC/data differences in momentum branch.
        """
        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)
        self.Canv.SetGrid()

        OutputName = self.OutputName + "_TrackProperties_cleaned"
        MomentumConstraint = self.MomentumConstraint
        self.OpenPDF(OutputName)

        HATVars = [["that", "that_fin"], ["bhat", "bhat_ini"]]

        for t,HATName in enumerate(HATVars):
            HAT = HATName[0]
            OTHERHAT = HATVars[t-1][0]




            VarMomentumPerInput = []
            for Input in self.Input:
                
                if "MC_Boff" not in Input.Title:
                    if HAT == 'that':
                        momVarName = "seletrk_bhat_inip"
                        MomentumConstraint = self.MomentumConstraint
                    if HAT == 'bhat':
                        momVarName = "seletrk_that_inip"
                        MomentumConstraint = self.MomentumConstraint + 200
                else:
                    if HAT == 'that':
                        momVarName = "truetrk_crossing_bhat_inip"
                    if HAT == 'bhat':
                        momVarName = "truetrk_crossing_that_inip"
                    
                    VarMomentumPerInput.append(momVarName)

            # Prepare per-input cuts
            CutPerInput = []
            for I, Input in enumerate(self.Input):
                print("Check in _cleaned: Input.Title is",Input.Title)
                momVar = VarMomentumPerInput[I]
                if "MC_Boff" not in Input.Title:
                    cut = (
                        f'({momVar} >= {MomentumConstraint} && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 '
                        f'&& seletrk_proj_{OTHERHAT}{HAT}_inipos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[2] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[2] != -999'
                        f'&& seletrk_{HAT}_inipos != -999 && seletrk_{HAT}_finpos != -999 '
                        f'&& (sqrt(pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[1]-seletrk_proj_{OTHERHAT}{HAT}_inipos[1],2) '
                        f'+ pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[2]-seletrk_proj_{OTHERHAT}{HAT}_inipos[2],2)) >= 300) '
                        f'&& seletrk_proj_{OTHERHAT}{HAT}_inipos[0] * seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != 1e6)'
                        f"&& (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    )
                else:
                    print("Check in _cleaned: momVar is", momVar)
                    cut = (
                        f'({momVar} >= {MomentumConstraint} && seletrk_nsfgseg == 1 && fabs(seletrk_' + OTHERHAT + '_pullmu)<1e6 '
                        f'&& seletrk_proj_{OTHERHAT}{HAT}_inipos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_inipos[2] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[1] != -999 && seletrk_proj_{OTHERHAT}{HAT}_finpos[2] != -999'
                        f'&& seletrk_{HAT}_inipos != -999 && seletrk_{HAT}_finpos != -999 '
                        f'&& (sqrt(pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[1]-seletrk_proj_{OTHERHAT}{HAT}_inipos[1],2) '
                        f'+ pow(seletrk_proj_{OTHERHAT}{HAT}_finpos[2]-seletrk_proj_{OTHERHAT}{HAT}_inipos[2],2)) >= 300) '
                        f'&& seletrk_proj_{OTHERHAT}{HAT}_inipos[0] * seletrk_proj_{OTHERHAT}{HAT}_finpos[0] != 1e6)'
                        f"&& (fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]-402.9600)<=0.1 || fabs(seletrk_proj_" + OTHERHAT +HAT + "_inipos[1]--398.4600)<=0.1)"
                    )


                #cut = '&& fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) <= 600 && fabs(seletrk_proj_' + OTHERHAT + HAT + '_inipos[0]) >= 400 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] <= -1800 && seletrk_proj_' + OTHERHAT + HAT + '_inipos[2] >=-2200'

                CutPerInput.append(cut)

            if HAT == 'that':
                # Variables to plot for this HAT
                VarsToPlot = [
                    # Coordinates (same variable for all inputs)
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[0]', f'{HAT} Projection entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[1]', f'{HAT} Projection entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[2]', f'{HAT} Projection entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),
                    
                    VarPlotHandler(f'seletrk_{HAT}_inipos[0]', f'{HAT} Detected entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[1]', f'{HAT} Detected entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[2]', f'{HAT} Detected entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler(f'seletrk_{HAT}_finpos[0]', f'{HAT} Detected exit X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[1]', f'{HAT} Detected exit Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[2]', f'{HAT} Detected exit Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),


                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[0],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[2],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[0],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane XY [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[2],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane YZ [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),                 # Momentum (special per input)

                    VarPlotHandler(f'180 / pi * atan2(seletrk_proj_{OTHERHAT}{HAT}_dir[0],seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(seletrk_proj_{OTHERHAT}{HAT}_dir[2],seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler("momentum", f'{HAT} momentum [MeV/c]', 'Momentum', [101, MomentumConstraint-100, 6000.], [0.65,0.65,0.9,0.9])
                ]
                
            if HAT == 'bhat':
                # Variables to plot for this HAT
                VarsToPlot = [
                    # Coordinates (same variable for all inputs)
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[0]', f'{HAT} Projection entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[1]', f'{HAT} Projection entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_proj_{OTHERHAT}{HAT}_pos[2]', f'{HAT} Projection entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),
                    
                    VarPlotHandler(f'seletrk_{HAT}_inipos[0]', f'{HAT} Detected entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[1]', f'{HAT} Detected entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_inipos[2]', f'{HAT} Detected entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler(f'seletrk_{HAT}_finpos[0]', f'{HAT} Detected exit X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[1]', f'{HAT} Detected exit Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'seletrk_{HAT}_finpos[2]', f'{HAT} Detected exit Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),


                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[0],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_inidir[2],-seletrk_{HAT}_inidir[1]) ', f'{HAT} Detected entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[0],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane XY [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_{HAT}_findir[2],-seletrk_{HAT}_findir[1])', f'{HAT} Detected exit angle // y in plane YZ [deg]', 'exit angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),                 # Momentum (special per input)

                    VarPlotHandler(f'180 / pi * atan2(-seletrk_proj_{OTHERHAT}{HAT}_dir[0],-seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane XY [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),
                    VarPlotHandler(f'180 / pi * atan2(-seletrk_proj_{OTHERHAT}{HAT}_dir[2],-seletrk_proj_{OTHERHAT}{HAT}_dir[1]) ', f'{HAT} Projection entry angle // y in plane YZ [deg]', 'entry angle [deg]', [501, -50, 50], [0.15,0.65,0.4,0.9]),

                    VarPlotHandler("momentum", f'{HAT} momentum [MeV/c]', 'Momentum', [101, MomentumConstraint-100, 6000.], [0.65,0.65,0.9,0.9])
                ]

            for Plt in VarsToPlot:
                self.Canv.Clear()

                # Legend
                nEntries = len(self.Input)
                lineH = 0.04
                y2 = 0.95
                y1 = y2 - nEntries * lineH
                Leg = TLegend(0.45, y1, 0.74, y2)
                Leg.SetTextSize(0.02)

                # Determine VarPerInput
                if "momentum" in Plt.Var:
                    VarPerInput = VarMomentumPerInput
                else:
                    VarPerInput = [Plt.Var for _ in self.Input]  # same for all inputs

                # Draw overlayed histograms
                self.Draw_MultiHistos(Plt.Var, Plt.Title, Leg,
                                    Plt.BinDef[0], Plt.BinDef[1], Plt.BinDef[2],
                                    CutPerInput, VarPerInput)

                self.PrintPDF(OutputName, Plt.Page)

        self.ClosePDF(OutputName)
        


# ============================================= #
if __name__ == "__main__":

    #   Do not display the canvas in a window, plot in a pdf
    gROOT.SetBatch()

    parser = OptionParser()
    usage = "usage: %prog [options] -o OUT TITLE1:FILE1 TITLE2:FILE2 ..."
    parser = OptionParser(usage=usage)
    parser.add_option('-o', '--out', dest='out', type="string", help="Output pdf file name base (Don't put .pdf at the end)", default="finalPlots")
    parser.add_option('-p', '--pagemode', dest='pagemode', action="store_true", help='Print one pdf for each plot')
    parser.add_option('-P', '--pngmode', dest='pngmode', action="store_true", help='Print one png for each plot')
    parser.add_option('-M', '--MomentumConstraint', dest='MomentumConstraint', type='float', default=0.0, help='Minimum momentum [MeV/c]')    
    (options, args) = parser.parse_args()
    if options.pngmode:
        options.pagemode = options.pngmode

    if len(args) < 1:
        print("ERROR: no input root file !")
        exit(1)

    
    
    
    FixStyle()
    gROOT.ForceStyle()
    Plotter = HatTrackingAndMatchingEfficiency(options,args)
    
    #Plotter.Make_ROOTfile()
    Plotter.Plot_MatchCountMap_XZ()
    Plotter.Plot_CountMap_XZ()
    Plotter.Plot_MatchEffiMap_XZ()
    Plotter.Plot_EffiMap_XZ()
    
    Plotter.Plot_MatchEffiVsLength()
    
    Plotter.Plot_MatchEffiVsMomentum()
    
    Plotter.Plot_MatchEffiVsPosition()
    
    Plotter.Plot_EffiVsMomentum()
    
    Plotter.Plot_EffiVsPosition()
    
    Plotter.Plot_EffiVsLength()
    
    Plotter.Plot_Matchings()
    
    Plotter.Plot_TrackProperties()
    Plotter.Plot_TrackProperties_cleaned()
    
    Plotter.Plot_TrackProperties_raw()    

    Plotter.Plot_histosVsLength()
    Plotter.Plot_MatchhistosVsLength()
    
    Plotter.Plot_histosVsMomemntum()
    Plotter.Plot_MatchhistosVsMomentum()
    
    Plotter.Plot_histosVsPosition()
    Plotter.Plot_MatchhistosVsPosition()
    
    
    
    Plotter.Plot_EffiVsPositionProg()
    
    Plotter.Plot_histosVsPositionProg()
    
    Plotter.Plot__EffiVsSFGNodes()
    
    Plotter.Plot_CountMap_Momentum()
    