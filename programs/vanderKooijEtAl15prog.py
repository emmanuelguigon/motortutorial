# van der Kooij K, Brenner E, van Beers RJ, Smeets JB (2015) Visuomotor adaptation:
# How forgetting keeps us conservative. PLoS One 10(2):e0117901.
# https://pubmed.ncbi.nlm.nih.gov/25723763
# https://doi.org/10.5061/dryad.sm925
#   file: pp1/output_big_2

try:
    from tutorial import *
    os.chdir(os.path.dirname(__file__))
except ModuleNotFoundError:
    print("Error: install tutorial.py")
    quit()

authors = "vanderKooijEtAl15"
datafilename = authors + "data" + ".csv"

basicfun_setfigureparameters()

figureformat = FORMATPNG
savefig = True
verbose = False
filtercutoff = DEFAULTFILTERCUTOFF
filterorder = DEFAULTFILTERORDER
samplingrate = 100
timestep = 1/samplingrate
unitscaling = 0.001

# load data
f = open(datafilename, "r+")
r = csv.reader(f, delimiter=",")
data = list(r)
f.close()

N = len(data) - 2
x = np.zeros(N)
y = np.zeros(N)
z = np.zeros(N)

cpt = 0
lcpt = 0
for ll in data:
    if cpt > 1:
        s = ll[0].split(" ")
        x[lcpt] = float(s[0])*unitscaling
        y[lcpt] = float(s[1])*unitscaling
        z[lcpt] = float(s[2])*unitscaling
        lcpt = lcpt + 1
    cpt = cpt + 1

# process data
N = lcpt
duration = N/samplingrate

t = np.linspace(0, duration, N)

derivativeorder = 1
vx = specfun_deriv(x, timestep, derivativeorder)
vy = specfun_deriv(y, timestep, derivativeorder)
vz = specfun_deriv(z, timestep, derivativeorder)
vel = np.sqrt(vx**2 + vy**2 + vz**2)

vel30 = basicfun_lowpassfiltering(vel, 30, samplingrate, filterorder)
vel10 = basicfun_lowpassfiltering(vel, 10, samplingrate, filterorder)
vel5 = basicfun_lowpassfiltering(vel, 5, samplingrate, filterorder)
vel2 = basicfun_lowpassfiltering(vel, 2, samplingrate, filterorder)

minjerkt, _, minjerkvel, _, _ = \
    specfun_minjerktrajectory(0.93, 0, 0.014, 0, 0.149, 0.02, 0, 1000)
minjerkt = minjerkt+0.37

# -----------------------------------------------------------------------------
# plot
# -----------------------------------------------------------------------------
figwith, figheight = 4, 2
figname = ''

hpan, vpan, k1, k2 = 1, 1, -1, -1
fig, axs = plt.subplots(hpan, vpan,
                        figsize=(vpan*figwith, hpan*figheight),
                        layout="constrained")

k1, k2, currentletter = basicfun_figpanelnum(k1, k2, hpan, vpan)
myax = basicfun_setaxis(axs, k1, k2, hpan, vpan)
xlabel, ylabel = 'Time (s)', 'Velocity (m/s)'
minx, maxx, miny, maxy = 0, max(minjerkt), 0, .35
xlim, ylim, xticks, yticks = basicfun_axisfunscaling(minx, maxx, miny, maxy, 0, False, False)

tt = 0.02+t/6
sc = 2.5
plotcurve(myax, (-0.03+minjerkt)/5, 0.235+minjerkvel/sc, GRAYCOLOR, DASHEDSTYLE, 2*DLW, 1)
plotcurve(myax, tt, 0.045+vel/sc, BLACKCOLOR, SOLIDSTYLE, 2*DLW, 1)
plotcurve(myax, tt, 0.085+vel30/sc, REDCOLOR, SOLIDSTYLE, 2*DLW, 1)
plotcurve(myax, tt, 0.125+vel10/sc, GREENCOLOR, SOLIDSTYLE, 2*DLW, 1)
plotcurve(myax, tt, 0.165+vel5/sc, BLUECOLOR, SOLIDSTYLE, 2*DLW, 1)
plotcurve(myax, tt, 0.205+vel2/sc, PURPLECOLOR, SOLIDSTYLE, 2*DLW, 1)

plottext(myax, 0.3, 0.090, '30 Hz', REDCOLOR, 8, dict(size=8), ALIGNLEFT, 0)
plottext(myax, 0.3, 0.130, '10 Hz', GREENCOLOR, 8, dict(size=8), ALIGNLEFT, 0)
plottext(myax, 0.3, 0.170, '5 Hz', BLUECOLOR, 8, dict(size=8), ALIGNLEFT, 0)
plottext(myax, 0.3, 0.210, '2 Hz', PURPLECOLOR, 8, dict(size=8), ALIGNLEFT, 0)

plotcurve(myax, minjerkt, minjerkvel, GRAYCOLOR, DASHEDSTYLE, 2*DLW, 1)
plotcurve(myax, t, vel, BLACKCOLOR, SOLIDSTYLE, 2*DLW, 1)
plotcurve(myax, t, vel2, PURPLECOLOR, SOLIDSTYLE, 2*DLW, 1)
plotcurve(myax, t, vel5, BLUECOLOR, SOLIDSTYLE, 2*DLW, 1)
plotcurve(myax, t, vel10, GREENCOLOR, SOLIDSTYLE, 2*DLW, 1)
plotcurve(myax, t, vel30, REDCOLOR, SOLIDSTYLE, 2*DLW, 1)

xticks, yticks = [0, 0.5, 1, 1.5], [0, 0.1, 0.2, 0.3]
figsetaxes(myax, xlim, ylim, xticks, yticks, xlabel, ylabel, [], [], False)

basicfun_savefig(figname, authors, figureformat, savefig, verbose)

plt.show()
