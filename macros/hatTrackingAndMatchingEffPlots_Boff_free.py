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


def plot_matching(self, inputs, hat, var, base):
    """
    Overlay Δ variables for all samples on the same plot
    Saves all plots to the class PDF.
    """

    variables = {
        "dx": (f"{hat} #DeltaX [mm]", 100, -50, 50),
        "dy": (f"{hat} #DeltaY [mm]", 100, -0.001, 0.001),
        "dz": (f"{hat} #DeltaZ [mm]", 100, -50, 50),
        "dr": (f"{hat} #DeltaR [mm]", 100, 0, 50),
        "dtheta": (f"{hat} #Delta#theta [deg]", 100, -10, 10),
    }

    for key, (xlabel, nb, xmin, xmax) in variables.items():

        self.Canv.Clear()
        self.Canv.SetLeftMargin(0.15)   # default is ~0.10
        self.Canv.SetBottomMargin(0.12)
        self.Canv.SetRightMargin(0.05)
        self.Canv.SetTopMargin(0.08)

        nEntries = len(inputs)
        lineH = 0.04
        y2 = 0.88
        y1 = y2 - nEntries * lineH
        leg = TLegend(0.60, y1, 0.92, y2)
        leg.SetTextSize(0.02)   # default ~0.04-0.05
        histos = []

        for i, Input in enumerate(inputs):
            tree = Input.MultiAna.GetTree("ana")
            if not tree:
                continue

            h = TH1F(f"h_{Input.Title}_{key}", f";{xlabel};Entries", nb, xmin, xmax)
            h.SetLineColor(i + 1)
            h.SetLineWidth(2)
            h.SetStats(0)
            # Axis titles
            h.GetXaxis().SetTitleSize(0.045)
            h.GetYaxis().SetTitleSize(0.045)

            # Axis tick labels (numbers)
            h.GetXaxis().SetLabelSize(0.035)
            h.GetYaxis().SetLabelSize(0.035)

            momVarName = "seletrk_that_inip" if "MC" not in Input.Title else "truetrk_crossing_det1_inip"
            
            c_tot = 0
            c_mom = 0
            c_1sfg = 0
            c_projval = 0
            c_cath = 0
            c_Lyz = 0
            c_surf = 0

            nentries = tree.GetEntries()
            for j in range(nentries):
                tree.GetEntry(j)
                c_tot += 1

                mom = getattr(tree, momVarName)
                if mom < self.MomentumConstraint or mom == -999:
                    continue
                c_mom += 1

                if getattr(tree, "seletrk_nsfgseg") != 1:
                    continue
                c_1sfg += 1

                try:
                    inipos = getattr(tree, f"seletrk_proj_sfg{hat}_inipos")
                    finpos = getattr(tree, f"seletrk_proj_sfg{hat}_finpos")
                    proj_pos = getattr(tree, f"seletrk_proj_sfg{hat}_pos")
                    ref_pos  = getattr(tree, f"seletrk_{var}pos")
                    proj_dir = getattr(tree, f"seletrk_proj_sfg{hat}_dir")
                    ref_dir  = getattr(tree, f"seletrk_{var}dir")
                except AttributeError:
                    continue

                if any(x == -999 for x in inipos) or any(x == -999 for x in finpos) or any(x == -999 for x in proj_pos): 
                    continue
                c_projval += 1

                if inipos[0] / finpos[0] <= 0:
                    continue
                c_cath += 1
                
                if abs(inipos[1]-448.9000)>0.1 and abs(inipos[1]--447.6000)>0.1:
                    continue
                c_surf += 1
                
                dy_len = finpos[1] - inipos[1]
                dz_len = finpos[2] - inipos[2]
                if np.sqrt(dy_len**2 + dz_len**2) < 300:
                    continue
                c_Lyz += 1
                

                dx = proj_pos[0] - ref_pos[0]
                dy = proj_pos[1] - ref_pos[1]
                dz = proj_pos[2] - ref_pos[2]

                dr = np.sqrt(dx**2 + dy**2 + dz**2)

                dot = sum([proj_dir[k] * ref_dir[k] for k in range(3)])
                norm = np.sqrt(sum([proj_dir[k]**2 for k in range(3)]) * sum([ref_dir[k]**2 for k in range(3)]))
                theta = np.degrees(np.arccos(max(-1,min(1,np.abs(dot) / norm)))) if norm > 0 else 0

                if key == "dx": h.Fill(dx)
                elif key == "dy": h.Fill(dy)
                elif key == "dz": h.Fill(dz)
                elif key == "dr": h.Fill(dr)
                elif key == "dtheta": h.Fill(theta)

            integral = h.Integral()
            if integral > 0:
                h.Scale(1.0 / integral)

            histos.append(h)
            # After filling the histogram 'h'
            # Get first and last bins within the plotting range
            first_bin = h.FindBin(xmin)
            last_bin  = h.FindBin(xmax)

            # Compute mean and RMS manually within these bins
            sumw  = 0.0
            sumwx = 0.0
            sumwx2 = 0.0

            for b in range(first_bin, last_bin + 1):
                w = h.GetBinContent(b)
                x = h.GetBinCenter(b)
                sumw   += w
                sumwx  += w * x
                sumwx2 += w * x * x

            if sumw > 0:
                mean = sumwx / sumw
                rms  = np.sqrt(sumwx2 / sumw - mean**2)
            else:
                mean, rms = 0.0, 0.0
                
            leg.AddEntry(h, Input.Title + f" (#mu = {mean:.3f} , #sigma = {rms:.3f})", "l")
            if 'X' in xlabel:
                print(f'In {hat} {Input.Title}:\nc_tot={c_tot}\nc_mom={c_mom} ({mom})\nc_1sfg={c_1sfg}\nc_projval={c_projval}\nc_cath={c_cath}\nc_surf={c_surf}\nc_Lyz={c_Lyz}\n\n')

        if not histos:
            continue

        maxY = max(h.GetMaximum() for h in histos)
        for i, h in enumerate(histos):
            #h.SetMinimum(0.1)     # IMPORTANT: must be >0 for log scale
            h.SetMaximum(maxY * 1.2)
            self.Canv.SetGrid()
            h.Draw("hist" if i == 0 else "hist same")
            # self.Canv.SetLogy()

        leg.Draw()
        self.PrintPDF(base, f"{hat}_{key}")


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
                    VAR = HATName[1]

                    if "MC" not in Input.Title:
                        momVar = "seletrk_that_inip"
                    else:
                        momVar = "truetrk_crossing_det1_inip"

                    if "MC" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inipos != -999'
                        ' && seletrk_' + HAT + '_finpos != -999'
                        ')'
                    )


                    self.Draw.DrawEff(self.Input[I].MultiAna, momVar,Bin, MomentumConstraint, 6000, extraCutNum,extraCutDenom,Superpose,'pur',self.Input[I].Title)
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +" efficiency;tHAT entry Momentum [MeV/c]")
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
        for b,Bin in enumerate([100,1]):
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
                        VAR = HATName[1]

                        if "MC" not in Input.Title:
                            momVar = "seletrk_that_inip"
                        else:
                            momVar = "truetrk_crossing_det1_inip"

                        if "MC" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inipos != -999'
                            ' && seletrk_' + HAT + '_finpos != -999'
                            ')'
                        )


                        self.Draw.DrawEff(self.Input[I].MultiAna, 'seletrk_proj_sfg' + VAR + f"_inipos[{index}]",Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'pur',self.Input[I].Title)
                        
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
                        VAR = HATName[1]

                        if "MC" not in Input.Title:
                            momVar = "seletrk_that_inip"
                        else:
                            momVar = "truetrk_crossing_det1_inip"

                        if "MC" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inipos != -999'
                            ' && seletrk_' + HAT + '_finpos != -999'
                            ')'
                        )


                        if HAT == 'that':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_sfg_inipos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'pur',self.Input[I].Title)
                        if HAT == 'bhat':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_sfg_finpos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'pur',self.Input[I].Title)
                        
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
        for b,Bin in enumerate([100,1]):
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
                    VAR = HATName[1]
                    
                    if "MC" not in Input.Title:
                        momVar = "seletrk_that_inip"
                    else:
                        momVar = "truetrk_crossing_det1_inip"
                    
                    if "MC" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inipos != -999'
                        ' && seletrk_' + HAT + '_finpos != -999'
                        ' && (sqrt('
                        '     pow(seletrk_proj_sfg' + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0], 2) +'
                        '     pow(seletrk_proj_sfg' + HAT + '_pos[1] - seletrk_' + VAR + 'pos[1], 2) +'
                        '     pow(seletrk_proj_sfg' + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2], 2)'
                        '   ) <= 50)'
                        ' && ('
                        'fabs(fabs(90 - acos('
                        '('
                        ' seletrk_proj_sfg' + HAT + '_dir[0]*seletrk_' + VAR + 'dir[0] +'
                        ' seletrk_proj_sfg' + HAT + '_dir[1]*seletrk_' + VAR + 'dir[1] +'
                        ' seletrk_proj_sfg' + HAT + '_dir[2]*seletrk_' + VAR + 'dir[2]'
                        ')'
                        '/'
                        'sqrt('
                        ' (pow(seletrk_proj_sfg' + HAT + '_dir[0],2) +'
                        '  pow(seletrk_proj_sfg' + HAT + '_dir[1],2) +'
                        '  pow(seletrk_proj_sfg' + HAT + '_dir[2],2))'
                        ' *'
                        ' (pow(seletrk_' + VAR + 'dir[0],2) +'
                        '  pow(seletrk_' + VAR + 'dir[1],2) +'
                        '  pow(seletrk_' + VAR + 'dir[2],2))'
                        ')'
                        ') * 180/pi)-90) < 10'   # 10 degrees in radians
                        ' )'
                        ')'
                        )
                    

                    self.Draw.DrawEff(self.Input[I].MultiAna, momVar,Bin,MomentumConstraint,6000, extraCutNum,extraCutDenom,Superpose,'pur',self.Input[I].Title)
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        HATvsMomEffi.GetXaxis().SetLimits(MomentumConstraint, 6000)
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +" efficiency;tHAT entry Momentum [MeV/c]")
                        HATvsMomEffi.GetHistogram().GetYaxis().SetRangeUser(0.5,1.002)
                    if b == 1:
                        Effi = "Efficiency"
                        if "SameSide" in OptList:
                            Effi = Effi+" SameSide"
                        RetText = " -> %s, %s %10s"%(Effi,HAT,self.Input[I].Title)
                        Plot = HATvsMomEffi = self.Draw.GetLastGraph()
                        Plot.GetXaxis().SetLimits(MomentumConstraint, 6000)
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
        for b,Bin in enumerate([100,1]):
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
                        VAR = HATName[1]

                        if "MC" not in Input.Title:
                            momVar = "seletrk_that_inip"
                        else:
                            momVar = "truetrk_crossing_det1_inip"

                        if "MC" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inipos != -999'
                            ' && seletrk_' + HAT + '_finpos != -999'
                            ' && (sqrt('
                            '     pow(seletrk_proj_sfg' + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0], 2) +'
                            '     pow(seletrk_proj_sfg' + HAT + '_pos[1] - seletrk_' + VAR + 'pos[1], 2) +'
                            '     pow(seletrk_proj_sfg' + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2], 2)'
                            '   ) <= 50)'
                            ' && ('
                            'fabs(fabs(90 - acos('
                            '('
                            ' seletrk_proj_sfg' + HAT + '_dir[0]*seletrk_' + VAR + 'dir[0] +'
                            ' seletrk_proj_sfg' + HAT + '_dir[1]*seletrk_' + VAR + 'dir[1] +'
                            ' seletrk_proj_sfg' + HAT + '_dir[2]*seletrk_' + VAR + 'dir[2]'
                            ')'
                            '/'
                            'sqrt('
                            ' (pow(seletrk_proj_sfg' + HAT + '_dir[0],2) +'
                            '  pow(seletrk_proj_sfg' + HAT + '_dir[1],2) +'
                            '  pow(seletrk_proj_sfg' + HAT + '_dir[2],2))'
                            ' *'
                            ' (pow(seletrk_' + VAR + 'dir[0],2) +'
                            '  pow(seletrk_' + VAR + 'dir[1],2) +'
                            '  pow(seletrk_' + VAR + 'dir[2],2))'
                            ')'
                            ') * 180/pi)-90) < 10'   # 10 degrees in radians
                            ' )'
                            ')'
                            )


                        self.Draw.DrawEff(self.Input[I].MultiAna, 'seletrk_proj_sfg' + HAT + f"_inipos[{index}]",Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'pur',self.Input[I].Title)
                        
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
                        VAR = HATName[1]

                        if "MC" not in Input.Title:
                            momVar = "seletrk_that_inip"
                        else:
                            momVar = "truetrk_crossing_det1_inip"

                        if "MC" not in Input.Title:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                        else:
                            extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                        extraCutNum = extraCutDenom + "&&"  + (
                            '(seletrk_' + HAT + '_inipos != -999'
                            ' && seletrk_' + HAT + '_finpos != -999'
                            ' && (sqrt('
                            '     pow(seletrk_proj_sfg' + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0], 2) +'
                            '     pow(seletrk_proj_sfg' + HAT + '_pos[1] - seletrk_' + VAR + 'pos[1], 2) +'
                            '     pow(seletrk_proj_sfg' + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2], 2)'
                            '   ) <= 50)'
                            ' && ('
                            'fabs(fabs(90 - acos('
                            '('
                            ' seletrk_proj_sfg' + HAT + '_dir[0]*seletrk_' + VAR + 'dir[0] +'
                            ' seletrk_proj_sfg' + HAT + '_dir[1]*seletrk_' + VAR + 'dir[1] +'
                            ' seletrk_proj_sfg' + HAT + '_dir[2]*seletrk_' + VAR + 'dir[2]'
                            ')'
                            '/'
                            'sqrt('
                            ' (pow(seletrk_proj_sfg' + HAT + '_dir[0],2) +'
                            '  pow(seletrk_proj_sfg' + HAT + '_dir[1],2) +'
                            '  pow(seletrk_proj_sfg' + HAT + '_dir[2],2))'
                            ' *'
                            ' (pow(seletrk_' + VAR + 'dir[0],2) +'
                            '  pow(seletrk_' + VAR + 'dir[1],2) +'
                            '  pow(seletrk_' + VAR + 'dir[2],2))'
                            ')'
                            ') * 180/pi)-90) < 10'   # 10 degrees in radians
                            ' )'
                            ')'
                            )


                        if HAT == 'that':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_sfg_inipos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'pur',self.Input[I].Title)
                        if HAT == 'bhat':
                            self.Draw.DrawEff(self.Input[I].MultiAna, f'seletrk_sfg_finpos[{index}]',Bin,minpos[index],maxpos[index], extraCutNum,extraCutDenom,Superpose,'pur',self.Input[I].Title)
                        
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
        for b,Bin in enumerate([100,1]):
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
                    VAR = HATName[1]
                    
                    if "MC" not in Input.Title:
                        momVar = "seletrk_that_inip"
                    else:
                        momVar = "truetrk_crossing_det1_inip"
                
                    if "MC" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inipos != -999'
                        ' && seletrk_' + HAT + '_finpos != -999'
                        ')'
                    )

                    
                    self.Draw.DrawEff(
                        Input.MultiAna,
                        'sqrt('
                        '         (pow(seletrk_proj_sfg' + VAR + '_finpos[0]-seletrk_proj_sfg' + VAR + '_inipos[0],2) +'
                        '          pow(seletrk_proj_sfg' + VAR + '_finpos[1]-seletrk_proj_sfg' + VAR + '_inipos[1],2) +'
                        '          pow(seletrk_proj_sfg' + VAR + '_finpos[2]-seletrk_proj_sfg' + VAR + '_inipos[2],2))'
                        ')',
                        Bin, 0, 2000,
                        extraCutNum,
                        extraCutDenom,
                        Superpose,
                        'pur',
                        Input.Title
                    )
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +" efficiency;" + VAR + " expected length [mm]")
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
                    self.PrintPDF(OutputName, HAT+'EffiVsLength')
                    
                if b == 1:
                    self.PrintPDF(OutputName, HAT+'EffiVsLength')
        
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
        nx, xmin, xmax = 50, -1000, 1000   # X [mm]
        nz, zmin, zmax = 50, -3000, -1000   # Z [mm]

        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetPalette(ROOT.kViridis)

        # =====================================
        for HATName in HATVars:

            HAT = HATName[0]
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
                if "MC" not in Input.Title:
                    momVar = "seletrk_that_inip"
                else:
                    momVar = "truetrk_crossing_det1_inip"

                # =====================================
                # Cuts (copied & aligned with your EffiVsLength)
                extraCutDenom = (
                    f"({momVar} >= {MomentumConstraint}"
                    f" && seletrk_nsfgseg == 1"
                    f" && seletrk_proj_sfg{HAT}_inipos != -999"
                    f" && seletrk_proj_sfg{HAT}_finpos != -999"
                    f" && (sqrt(pow(seletrk_proj_sfg{HAT}_finpos[1]"
                    f" - seletrk_proj_sfg{HAT}_inipos[1],2)"
                    f" + pow(seletrk_proj_sfg{HAT}_finpos[2]"
                    f" - seletrk_proj_sfg{HAT}_inipos[2],2)) >= 300)"
                    f" && seletrk_proj_sfg{HAT}_inipos[0]"
                    f" / seletrk_proj_sfg{HAT}_finpos[0] > 0"
                    f" && (fabs(seletrk_proj_sfg{HAT}_inipos[1]-448.9000)<=0.1"
                    f" || fabs(seletrk_proj_sfg{HAT}_inipos[1]--447.6000)<=0.1))"
                )

                extraCutNum = extraCutDenom + (
                    f" && seletrk_{HAT}_inipos != -999"
                    f" && seletrk_{HAT}_finpos != -999"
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
                xexpr = f"seletrk_proj_sfg{HAT}_inipos[0]"
                zexpr = f"seletrk_proj_sfg{HAT}_inipos[2]"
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
                hEff.SetMinimum(0.0)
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
                hEff2.SetMinimum(0.0)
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
        nx, xmin, xmax = 50, -1000, 1000   # X [mm]
        nz, zmin, zmax = 50, -3000, -1000   # Z [mm]

        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetPalette(ROOT.kViridis)

        # =====================================
        for HATName in HATVars:

            HAT = HATName[0]
            VAR = HATName[1]

            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetRightMargin(0.15)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)

                tree = Input.MultiAna.GetTree("ana")
                if not tree:
                    continue

                if "MC" not in Input.Title:
                    momVar = "seletrk_that_inip"
                else:
                    momVar = "truetrk_crossing_det1_inip"
                

                # Momentum variable
                if "MC" not in Input.Title:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                else:
                    extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                extraCutNum = extraCutDenom + "&&"  + (
                '(seletrk_' + HAT + '_inipos != -999'
                ' && seletrk_' + HAT + '_finpos != -999'
                ' && (sqrt('
                '     pow(seletrk_proj_sfg' + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0], 2) +'
                '     pow(seletrk_proj_sfg' + HAT + '_pos[1] - seletrk_' + VAR + 'pos[1], 2) +'
                '     pow(seletrk_proj_sfg' + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2], 2)'
                '   ) <= 50)'
                ' && ('
                'fabs(fabs(90 - acos('
                '('
                ' seletrk_proj_sfg' + HAT + '_dir[0]*seletrk_' + VAR + 'dir[0] +'
                ' seletrk_proj_sfg' + HAT + '_dir[1]*seletrk_' + VAR + 'dir[1] +'
                ' seletrk_proj_sfg' + HAT + '_dir[2]*seletrk_' + VAR + 'dir[2]'
                ')'
                '/'
                'sqrt('
                ' (pow(seletrk_proj_sfg' + HAT + '_dir[0],2) +'
                '  pow(seletrk_proj_sfg' + HAT + '_dir[1],2) +'
                '  pow(seletrk_proj_sfg' + HAT + '_dir[2],2))'
                ' *'
                ' (pow(seletrk_' + VAR + 'dir[0],2) +'
                '  pow(seletrk_' + VAR + 'dir[1],2) +'
                '  pow(seletrk_' + VAR + 'dir[2],2))'
                ')'
                ') * 180/pi)-90) < 10'   # 10 degrees in radians
                ' )'
                ')'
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
                xexpr = f"seletrk_proj_sfg{HAT}_inipos[0]"
                zexpr = f"seletrk_proj_sfg{HAT}_inipos[2]"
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
                hEff.SetMinimum(0.0)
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
                hEff2.SetMinimum(0.0)
                hEff2.SetMaximum(1.0)

                # =====================================
                # Draw
                hEff2.Draw("COLZ")

                self.PrintPDF(OutputName, f"{Input.Title}_SFG_MatchEffiMap_XZ")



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
        nx, xmin, xmax = 50, -1000, 1000   # X [mm]
        nz, zmin, zmax = 50, -3000, -1000  # Z [mm]

        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetPalette(ROOT.kViridis)
        ROOT.gStyle.SetNumberContours(255)

        # =====================================
        for HATName in HATVars:

            HAT = HATName[0]
            VAR = HATName[1]

            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetRightMargin(0.16)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)

                tree = Input.MultiAna.GetTree("ana")
                if not tree:
                    continue

                # Momentum variable
                momVar = (
                    "seletrk_that_inip"
                    if "MC" not in Input.Title
                    else "truetrk_crossing_det1_inip"
                )

                # =====================================
                # Cuts (same as Match efficiency numerator)
                extraCut = (
                    f"({momVar} >= {MomentumConstraint}"
                    f" && seletrk_nsfgseg == 1"
                    f" && seletrk_proj_sfg{HAT}_inipos != -999"
                    f" && seletrk_proj_sfg{HAT}_finpos != -999)"
                )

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
                xexpr = f"seletrk_proj_sfg{HAT}_inipos[0]"
                zexpr = f"seletrk_proj_sfg{HAT}_inipos[2]"
                expr  = f"{zexpr}:{xexpr}"

                tree.Draw(f"{expr}>>{hCounts.GetName()}", extraCut, "goff")

                # =====================================
                # Draw
                hCounts.Draw("COLZ")
                self.Canv.SetLogz()   # VERY important for occupancies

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
                self.Canv.SetLogz()   # VERY important for occupancies

                self.PrintPDF(OutputName, f"{Input.Title}_SFG_CountMap_XZ")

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
        nx, xmin, xmax = 50, -1000, 1000   # X [mm]
        nz, zmin, zmax = 50, -3000, -1000  # Z [mm]

        ROOT.gStyle.SetOptStat(0)
        ROOT.gStyle.SetPalette(ROOT.kViridis)
        ROOT.gStyle.SetNumberContours(255)

        # =====================================
        for HATName in HATVars:

            HAT = HATName[0]
            VAR = HATName[1]

            for I, Input in enumerate(self.Input):

                self.Canv.Clear()
                self.Canv.SetRightMargin(0.16)
                self.Canv.SetLeftMargin(0.12)
                self.Canv.SetBottomMargin(0.12)

                tree = Input.MultiAna.GetTree("ana")
                if not tree:
                    continue

                # Momentum variable
                momVar = (
                    "seletrk_that_inip"
                    if "MC" not in Input.Title
                    else "truetrk_crossing_det1_inip"
                )

                # =====================================
                # Cuts (same as Match efficiency numerator)
                extraCut = (
                    f"({momVar} >= {MomentumConstraint}"
                    f" && seletrk_nsfgseg == 1"
                    f" && seletrk_proj_sfg{HAT}_inipos != -999"
                    f" && seletrk_proj_sfg{HAT}_finpos != -999"
                    f" && (sqrt(pow(seletrk_proj_sfg{HAT}_finpos[1]"
                    f" - seletrk_proj_sfg{HAT}_inipos[1],2)"
                    f" + pow(seletrk_proj_sfg{HAT}_finpos[2]"
                    f" - seletrk_proj_sfg{HAT}_inipos[2],2)) >= 300)"
                    f" && seletrk_proj_sfg{HAT}_inipos[0]"
                    f" / seletrk_proj_sfg{HAT}_finpos[0] > 0"
                    f" && (fabs(seletrk_proj_sfg{HAT}_inipos[1]-448.9000)<=0.1"
                    f" || fabs(seletrk_proj_sfg{HAT}_inipos[1]--447.6000)<=0.1)"
                    f" && seletrk_{HAT}_inipos != -999"
                    f" && seletrk_{HAT}_finpos != -999"
                    f" && (sqrt("
                    f"pow(seletrk_proj_sfg{HAT}_pos[0] - seletrk_{VAR}pos[0],2) +"
                    f"pow(seletrk_proj_sfg{HAT}_pos[1] - seletrk_{VAR}pos[1],2) +"
                    f"pow(seletrk_proj_sfg{HAT}_pos[2] - seletrk_{VAR}pos[2],2)"
                    f") <= 50)"
                    f" && fabs("
                    f"fabs(90 - acos((" 
                    f"seletrk_proj_sfg{HAT}_dir[0]*seletrk_{VAR}dir[0] +"
                    f"seletrk_proj_sfg{HAT}_dir[1]*seletrk_{VAR}dir[1] +"
                    f"seletrk_proj_sfg{HAT}_dir[2]*seletrk_{VAR}dir[2]"
                    f") / sqrt("
                    f"(pow(seletrk_proj_sfg{HAT}_dir[0],2) +"
                    f" pow(seletrk_proj_sfg{HAT}_dir[1],2) +"
                    f" pow(seletrk_proj_sfg{HAT}_dir[2],2)) *"
                    f"(pow(seletrk_{VAR}dir[0],2) +"
                    f" pow(seletrk_{VAR}dir[1],2) +"
                    f" pow(seletrk_{VAR}dir[2],2))"
                    f")) * 180/pi) - 90) < 10)"
                )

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
                xexpr = f"seletrk_proj_sfg{HAT}_inipos[0]"
                zexpr = f"seletrk_proj_sfg{HAT}_inipos[2]"
                expr  = f"{zexpr}:{xexpr}"

                tree.Draw(f"{expr}>>{hCounts.GetName()}", extraCut, "goff")

                # =====================================
                # Draw
                hCounts.Draw("COLZ")
                self.Canv.SetLogz()   # VERY important for occupancies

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
                self.Canv.SetLogz()   # VERY important for occupancies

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
        for b,Bin in enumerate([100,1]):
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
                    VAR = HATName[1]
                    
                    if "MC" not in Input.Title:
                        momVar = "seletrk_that_inip"
                    else:
                        momVar = "truetrk_crossing_det1_inip"
                    
                    if "MC" not in Input.Title:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                    else:
                        extraCutDenom = '('+momVar + ' >= ' + str(MomentumConstraint) + ' && seletrk_nsfgseg == 1 && seletrk_proj_sfg' + HAT + '_inipos != -999 && seletrk_proj_sfg' + HAT + '_finpos != -999' + "&& (sqrt(pow(seletrk_proj_sfg" + HAT + "_finpos[1]-seletrk_proj_sfg" + HAT + "_inipos[1],2) + pow(seletrk_proj_sfg" + HAT + "_finpos[2]-seletrk_proj_sfg" + HAT + "_inipos[2],2)) >= 300) && seletrk_proj_sfg" + HAT + "_inipos[0] / seletrk_proj_sfg" + HAT + "_finpos[0] >0) && (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                    extraCutNum = extraCutDenom + "&&"  + (
                        '(seletrk_' + HAT + '_inipos != -999'
                        ' && seletrk_' + HAT + '_finpos != -999'
                        ' && (sqrt('
                        '     pow(seletrk_proj_sfg' + HAT + '_pos[0] - seletrk_' + VAR + 'pos[0], 2) +'
                        '     pow(seletrk_proj_sfg' + HAT + '_pos[1] - seletrk_' + VAR + 'pos[1], 2) +'
                        '     pow(seletrk_proj_sfg' + HAT + '_pos[2] - seletrk_' + VAR + 'pos[2], 2)'
                        '   ) <= 50)'
                        ' && ('
                        'fabs(fabs(90 - acos('
                        '('
                        ' seletrk_proj_sfg' + HAT + '_dir[0]*seletrk_' + VAR + 'dir[0] +'
                        ' seletrk_proj_sfg' + HAT + '_dir[1]*seletrk_' + VAR + 'dir[1] +'
                        ' seletrk_proj_sfg' + HAT + '_dir[2]*seletrk_' + VAR + 'dir[2]'
                        ')'
                        '/'
                        'sqrt('
                        ' (pow(seletrk_proj_sfg' + HAT + '_dir[0],2) +'
                        '  pow(seletrk_proj_sfg' + HAT + '_dir[1],2) +'
                        '  pow(seletrk_proj_sfg' + HAT + '_dir[2],2))'
                        ' *'
                        ' (pow(seletrk_' + VAR + 'dir[0],2) +'
                        '  pow(seletrk_' + VAR + 'dir[1],2) +'
                        '  pow(seletrk_' + VAR + 'dir[2],2))'
                        ')'
                        ') * 180/pi)-90) < 10'   # 10 degrees in radians
                        ' )'
                        ')'
                        )
                    

                    
                    self.Draw.DrawEff(
                        Input.MultiAna,
                        'sqrt('
                        '         (pow(seletrk_proj_sfg' + HAT + '_finpos[0]-seletrk_proj_sfg' + HAT + '_inipos[0],2) +'
                        '          pow(seletrk_proj_sfg' + HAT + '_finpos[1]-seletrk_proj_sfg' + HAT + '_inipos[1],2) +'
                        '          pow(seletrk_proj_sfg' + HAT + '_finpos[2]-seletrk_proj_sfg' + HAT + '_inipos[2],2))'
                        ')',
                        Bin, 0, 2000,
                        extraCutNum,
                        extraCutDenom,
                        Superpose,
                        'pur',
                        Input.Title
                    )
                    
                    if not I:
                        HATvsMomEffi = self.Draw.GetLastGraph()
                        FixStyle()
                        HATvsMomEffi.SetTitle(HAT +" efficiency;" + HAT + " expected length [mm]")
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
                    self.PrintPDF(OutputName, HAT+'MatchEffiVsLength')
                    
                if b == 1:
                    self.PrintPDF(OutputName, HAT+'MatchEffiVsLength')
                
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

        for HATName in HATVars:
            HAT = HATName[0]

            # Prepare per-input momentum variable for cuts
            VarMomentumPerInput = [
                "seletrk_that_inip" if "MC" not in Input.Title else "truetrk_crossing_det1_inip"
                for Input in self.Input
            ]

            # Prepare per-input cuts
            CutPerInput = []
            for I, Input in enumerate(self.Input):
                momVar = VarMomentumPerInput[I]
                if "MC" not in Input.Title:
                    cut = (
                        f'({momVar} >= {MomentumConstraint} && seletrk_nsfgseg == 1 '
                        f'&& seletrk_proj_sfg{HAT}_inipos != -999 && seletrk_proj_sfg{HAT}_finpos != -999 '
                        f'&& (sqrt(pow(seletrk_proj_sfg{HAT}_finpos[1]-seletrk_proj_sfg{HAT}_inipos[1],2) '
                        f'+ pow(seletrk_proj_sfg{HAT}_finpos[2]-seletrk_proj_sfg{HAT}_inipos[2],2)) >= 300) '
                        f'&& seletrk_proj_sfg{HAT}_inipos[0] / seletrk_proj_sfg{HAT}_finpos[0] >0)'
                        f"&& (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                    )
                else:
                    cut = (
                        f'({momVar} >= {MomentumConstraint} && seletrk_nsfgseg == 1 '
                        f'&& seletrk_proj_sfg{HAT}_inipos != -999 && seletrk_proj_sfg{HAT}_finpos != -999 '
                        f'&& (sqrt(pow(seletrk_proj_sfg{HAT}_finpos[1]-seletrk_proj_sfg{HAT}_inipos[1],2) '
                        f'+ pow(seletrk_proj_sfg{HAT}_finpos[2]-seletrk_proj_sfg{HAT}_inipos[2],2)) >= 300) '
                        f'&& seletrk_proj_sfg{HAT}_inipos[0] / seletrk_proj_sfg{HAT}_finpos[0] >0)'
                        f"&& (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"

                    )
                CutPerInput.append(cut)

            # Variables to plot for this HAT
            VarsToPlot = [
                # Coordinates (same variable for all inputs)
                VarPlotHandler(f'seletrk_proj_sfg{HAT}_pos[0]', f'{HAT} Projection entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_proj_sfg{HAT}_pos[1]', f'{HAT} Projection entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_proj_sfg{HAT}_pos[2]', f'{HAT} Projection entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),
                
                VarPlotHandler(f'seletrk_{HAT}_inipos[0]', f'{HAT} Detected entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_{HAT}_inipos[1]', f'{HAT} Detected entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_{HAT}_inipos[2]', f'{HAT} Detected entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),

                VarPlotHandler(f'seletrk_{HAT}_finpos[0]', f'{HAT} Detected exit X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_{HAT}_finpos[1]', f'{HAT} Detected exit Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_{HAT}_finpos[2]', f'{HAT} Detected exit Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),

                VarPlotHandler(f'180 / pi * acos(-seletrk_{HAT}_inidir[1] / sqrt( pow(seletrk_{HAT}_inidir[0] ,2) + pow(seletrk_{HAT}_inidir[1] ,2) + pow(seletrk_{HAT}_inidir[2] ,2) ))', f'{HAT} Detected enry angle // -y [deg]', 'entry angle [deg]', [101, 0,50], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'180 / pi * acos(-seletrk_{HAT}_findir[1] / sqrt( pow(seletrk_{HAT}_findir[0] ,2) + pow(seletrk_{HAT}_findir[1] ,2) + pow(seletrk_{HAT}_findir[2] ,2) ))', f'{HAT} Detected exit angle // -y [deg]', 'exit angle [deg]', [101, 0,50], [0.15,0.65,0.4,0.9]),
                # Momentum (special per input)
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

        for HATName in HATVars:
            HAT = HATName[0]

            # Prepare per-input momentum variable for cuts
            VarMomentumPerInput = [
                "seletrk_that_inip" if "MC" not in Input.Title else "truetrk_crossing_det1_inip"
                for Input in self.Input
            ]

            # Prepare per-input cuts
            CutPerInput = []
            for I, Input in enumerate(self.Input):
                print("Check in _cleaned: Input.Title is",Input.Title)
                momVar = VarMomentumPerInput[I]
                if "MC" not in Input.Title:
                    cut = (
                        f'({momVar} >= {MomentumConstraint} && seletrk_nsfgseg == 1 '
                        f'&& seletrk_proj_sfg{HAT}_inipos != -999 && seletrk_proj_sfg{HAT}_finpos != -999 '
                        f'&& seletrk_{HAT}_inipos != -999 && seletrk_{HAT}_finpos != -999 '
                        f'&& (sqrt(pow(seletrk_proj_sfg{HAT}_finpos[1]-seletrk_proj_sfg{HAT}_inipos[1],2) '
                        f'+ pow(seletrk_proj_sfg{HAT}_finpos[2]-seletrk_proj_sfg{HAT}_inipos[2],2)) >= 300) '
                        f'&& seletrk_proj_sfg{HAT}_inipos[0] / seletrk_proj_sfg{HAT}_finpos[0] >0)'
                        f"&& (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                    )
                else:
                    print("Check in _cleaned: momVar is", momVar)
                    cut = (
                        f'({momVar} >= {MomentumConstraint} && seletrk_nsfgseg == 1 '
                        f'&& seletrk_proj_sfg{HAT}_inipos != -999 && seletrk_proj_sfg{HAT}_finpos != -999 '
                        f'&& seletrk_{HAT}_inipos != -999 && seletrk_{HAT}_finpos != -999 '
                        f'&& (sqrt(pow(seletrk_proj_sfg{HAT}_finpos[1]-seletrk_proj_sfg{HAT}_inipos[1],2) '
                        f'+ pow(seletrk_proj_sfg{HAT}_finpos[2]-seletrk_proj_sfg{HAT}_inipos[2],2)) >= 300) '
                        f'&& seletrk_proj_sfg{HAT}_inipos[0] / seletrk_proj_sfg{HAT}_finpos[0] >0)'
                        f"&& (fabs(seletrk_proj_sfg" + HAT + "_inipos[1]-448.9000)<=0.1 || fabs(seletrk_proj_sfg" + HAT + "_inipos[1]--447.6000)<=0.1)"
                    )
                CutPerInput.append(cut)

            # Variables to plot for this HAT
            VarsToPlot = [
                # Coordinates (same variable for all inputs)
                VarPlotHandler(f'seletrk_proj_sfg{HAT}_pos[0]', f'{HAT} Projection entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_proj_sfg{HAT}_pos[1]', f'{HAT} Projection entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_proj_sfg{HAT}_pos[2]', f'{HAT} Projection entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),
                
                VarPlotHandler(f'seletrk_{HAT}_inipos[0]', f'{HAT} Detected entry X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_{HAT}_inipos[1]', f'{HAT} Detected entry Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_{HAT}_inipos[2]', f'{HAT} Detected entry Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),

                VarPlotHandler(f'seletrk_{HAT}_finpos[0]', f'{HAT} Detected exit X [mm]', 'X [mm]', [101, -1100.0, 1100], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_{HAT}_finpos[1]', f'{HAT} Detected exit Y [mm]', 'Y [mm]', [101, -1200.0, 1200], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'seletrk_{HAT}_finpos[2]', f'{HAT} Detected exit Z [mm]', 'Z [mm]', [101, -2900.0, -900.0], [0.15,0.65,0.4,0.9]),


                VarPlotHandler(f'180 / pi * acos(-seletrk_{HAT}_inidir[1] / sqrt( pow(seletrk_{HAT}_inidir[0] ,2) + pow(seletrk_{HAT}_inidir[1] ,2) + pow(seletrk_{HAT}_inidir[2] ,2) ))', f'{HAT} Detected enry angle // -y [deg]', 'entry angle [deg]', [101, 0,50], [0.15,0.65,0.4,0.9]),
                VarPlotHandler(f'180 / pi * acos(-seletrk_{HAT}_findir[1] / sqrt( pow(seletrk_{HAT}_findir[0] ,2) + pow(seletrk_{HAT}_findir[1] ,2) + pow(seletrk_{HAT}_findir[2] ,2) ))', f'{HAT} Detected exit angle // -y [deg]', 'exit angle [deg]', [101, 0,50], [0.15,0.65,0.4,0.9]),
                # Momentum (special per input)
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
    Plotter.Plot_MatchCountMap_XZ()
    Plotter.Plot_CountMap_XZ()
    Plotter.Plot_MatchEffiMap_XZ()
    Plotter.Plot_EffiMap_XZ()
    """
    Plotter.Plot_MatchEffiVsLength()
    Plotter.Plot_MatchEffiVsMomentum()
    Plotter.Plot_MatchEffiVsPosition()
    Plotter.Plot_EffiVsMomentum()
    Plotter.Plot_EffiVsPosition()
    Plotter.Plot_EffiVsLength()
    Plotter.Plot_Matchings()
    """
    Plotter.Plot_TrackProperties()
    Plotter.Plot_TrackProperties_cleaned()
    