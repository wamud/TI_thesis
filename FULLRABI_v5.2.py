import subprocess
import numpy as np
import matplotlib.pyplot as plt
import time
import qutip
import sys
import math
from colorsys import hls_to_rgb
from collections import defaultdict
from scipy import optimize

# Run this in virtual environment: 'fullrabivenv'

# v5.2 instead of running the rabi experiment many times from within this python wrapper, the experiment can be constantly run just by running the file d3rabi_v3 (compiled from d3rabi_v3.c) and this python file can be run whenever, opening the results file.

# v5: first one with errors. Uses post-selection but discards other results rather than saving them.
# v4: added "group by theta"

# Notes from FULLRABI_v2 explaining bigger picture: 

# This code, started 14 September 2022, runs a logical rabi experiment
# using a transversally injected state, i.e. rotate all the data qubits then
# do the parity checks of all the stabilisers, then measure Z_L. Rinse and repeat.
# This code notes what the trajectory was and whether the state collapsed to logical 0 or 1.
# It then finds what theta_logical should be for that trajectory (if not already found;
# updated 6/12/22 to use equations (saved in aL_D3.txt and bL_D3.txt) found using mathematica code 'ant - transversal analytical D3 v5.nb' to find theta_logical rather than definestabs & findlogicalcoords.py).
# After repeating this many times we have probability estimates for each trajectory. 
# These are plotted against the theta_logical for the state in each trajectory to give a Rabi curve.

# Note on ordering by trajectory:
# e.g. trajectory 300 in binary is 000100101100, which is the state's eigenvalues of the 12 stabilisers. This example has X stabiliser eigvals of 000100 and Z stab eigvals of 101100, where 1 is -1 and 0 is +1 (so 0 = 000000000000 is the usual +1 eigenstate of all the stabs)



# # If using command line inputs:
# p_error = float(sys.argv[1])   # insert values from command line (e.g.  python3 FULLRABI_v5.py 0.0005 3 1_000_000) 
# dist = int(sys.argv[2])
# samples = int(sys.argv[3])




def giveMoreExactValues(θ,φ):
    # We will be subbing values of a=cos(θ/2) and b=e^(iφ)*sin(θ/2) (from the initial state of n rotated qubits (a|0> + b|1>)^n)
    # into the analytical equations for aL and bL in filea and fileb. Numpy introduces a lot of numerical errors though.
    # For example, sin(2*np.pi / 2) ≠ 0. Hence need to do a bit of tinkering here to get more exact values for a and b:

    #Here are some exact values for theta:

    if θ == 2*np.pi:
        cosθon2 = -1
        sinθon2 = 0
    elif θ == np.pi:
        cosθon2 = 0
        sinθon2 = 1
    elif θ == 0.5*np.pi:
        c = 0.7071067811865475244008443621048490392848359376884740365883398689953662392310535194251937671638207863675069231154561485124624180279253686063220607485499679157066113329637527963778999752505763910302857350547799858029851372672984310073642587093204445993047761646152421543571607254198813018139976257039948436266982731659044148203103076291761975273728751438799808649177876101687659285056771873017042494235801934499853495024075152720138951582271239115342464684593107902892315557983343565065078092844936186176442546324306247
        cosθon2 = c
        sinθon2 = c

    elif θ == 1.5*np.pi:
        c = 0.7071067811865475244008443621048490392848359376884740365883398689953662392310535194251937671638207863675069231154561485124624180279253686063220607485499679157066113329637527963778999752505763910302857350547799858029851372672984310073642587093204445993047761646152421543571607254198813018139976257039948436266982731659044148203103076291761975273728751438799808649177876101687659285056771873017042494235801934499853495024075152720138951582271239115342464684593107902892315557983343565065078092844936186176442546324306247
        cosθon2 = -c
        sinθon2 = c
    # elif θ == 7*np.pi/8:
        # cosθon2 = 0.195090322016128267848284868477022240927691617751954807754502089494763318785924580225325309234090381730992070105536611758965799834847607388826591434427552071609461968800368541406340990778672482876294780099080346776443730183027931917537989861258456667025731263924584964200153894836250465831928554723818708921835149190078236881898892695024212958043909589362065670501747286702576028923828164299618278957604139950704205164167518430815244864526180355930338185004302566840934726674186221019671544334876057352355431553003905672183128794774965050246082812166207693042719720630578951551354505204668896423033364176769180659222493609557976665298459281048029011718619960106013784519204975529213787027047295427053782651333205341776163755727803937852799490078182305998749998123551148530377469065069087472195521301492311040384816327009258028479523127416199097987040356088474065078658472684157740141479879686895104927241974061190750523979422127541540070611059889808850622298279215439993364661609020753712509076232693050412202553869705638482349490921098878100420463065242030222614186177355923069981280454077789198630442683704990349229824272896922786287636923014220438629817737159966172181890624476212971380311083163992137048984244149199680501065590706089650301025997669894486736316401134553832321619531553898439231121033760719027110288028415003241952499714718645314557134942046452587061814765272473422405635910416803702484472183715808316289682381693829662686515400835600835365617661549724387060029928841114340344022796107441002226162026092036830173987335795922302976517449581494430634823080901206820243337760648212969352538651475158035337737996038495474981126395491908856507480369138632771138786692570977604865083142256320937252527415311903841115560921824099383940638189283613814622259866012357660362355396501793938200661773535555606957212526218889038703563288291969736222836476342329568468413560763268239117013641737048566353584664646199191096703975860421735208054704771634922619973141304685234240305526439161200319363003855592731868734708239120719145253284710249936795160236938574132644137
        # sinθon2 = 0.9807852804032304491261822361342390369739337308933360950029160885453065135496050639150649858533007632598948662798775784681310960848381701091485451909052981223580423918286860736338652741318972946739839332937486597435047390244869403252433116449612877676624274785105265658772764361560079035227698048820627724374873999548813877728693895193453570149596600565114596216808811598974974376637649736484339907745256748778850919666529636079121537087166579311692869625392730877273169182359525555967002080191631891777385320737152586760573313838758177972229360952418770644878194072961014142561469497983941173015281678513506977368248549117568681406296661672515780967848295595313183626978459266364655599277726571034191824647267066122286157397777810017310280906084874980384570416361485703534799986923778386115367396266286124759179569750440786872680071119173791762535549115348387964301228952946521613775493268121499714518794089237664232621492243933388271076478675294076659927687655752891775417643816463078769886597115145615435177901462367925444974705108848116707152307340310238739390557442102857543313360251970133052691748216064136906864520735657831681544433096797253795653256770007057090704374733196928541263641224763371566271421656871895916062786011162846545380849890444525135370632508538800300349197628448240221271159390231407146032768378316691612795668522124590960977442823530365569835296708891875755722950757618832430641346381978272284525288876796275570164418754763898634527764552359856187958505988157473827614802463618978944582588582967301208385707093222539875594256501722380264559567050690811024888510523327496337032954544999402033977754414176710618627463341200553732106701470713982314668003845606313544261067100621668803959665436814740182290546307513811481832355693826638447027578456422067372646679502054749857993518366982988908222022340405147341586081888969125095509043051366223547239750445994161571362716146060070274394680981444195465772489644992433114044920571858085365066818293679195239296860280529833397422606174648244104569986251289742797717764317056651198938748605307985488441762799620594753356231459683196574146707206989252094300785783538087750023979931429925821784749437212662315641801211254007627816205274788983641801842624165977271723767966983158688194256913775358497297023928310943965634980238603800048138728826592896178075639054029477302830755012110775065234933497986822343358627964500010176899458595377662685005375022370914533248705202435
    elif θ == np.pi/8:
        cosθon2 = 0.980785280403230449126182236134239036973933730893336095002916088545306513549605063915064985853300763259894866279877578468131096084838170109148545190905298122358042391828686073633865274131897294673983933293748659743504739024486940325243311644961287767662427478510526565877276436156007903522769804882062772437487399954881387772869389519345357014959660056511459621680881159897497437663764973648433990774525674877885091966652963607912153708716657931169286962539273087727316918235952555596700208019163189177738532073715258676057331383875817797222936095241877064487819407296101414256146949798394117301528167851350697736824854911756868140629666167251578096784829559531318362697845926636465559927772657103419182464726706612228615739777781001731028090608487498038457041636148570353479998692377838611536739626628612475917956975044078687268007111917379176253554911534838796430122895294652161377549326812149971451879408923766423262149224393338827107647867529407665992768765575289177541764381646307876988659711514561543517790146236792544497470510884811670715230734031023873939055744210285754331336025197013305269174821606413690686452
        sinθon2 = 0.195090322016128267848284868477022240927691617751954807754502089494763318785924580225325309234090381730992070105536611758965799834847607388826591434427552071609461968800368541406340990778672482876294780099080346776443730183027931917537989861258456667025731263924584964200153894836250465831928554723818708921835149190078236881898892695024212958043909589362065670501747286702576028923828164299618278957604139950704205164167518430815244864526180355930338185004302566840934726674186221019671544334876057352355431553003905672183128794774965050246082812166207693042719720630578951551354505204668896423033364176769180659222493609557976665298459281048029011718619960106013784519204975529213787027047295427053782651333205341776163755727803937852799490078182305998749998123551148530377469065069087472195521301492311040384816327009258028479523127416199097987040356088474065078658472684157740141479879686895104927241974061190750523979422127541540070611059889808850622298279215439993364661609020753712509076232693050412202553869705638482349490921098878100420463065242030222614186177355923069981280454077789198630442683704990349229824272896922786287636923014220438629817737159966172181890624476212971380311083163992137048984244149199680501065590706089650301025997669894486736316401134553832321619531553898439231121033760719027110288028415003241952499714718645314557134942046452587061814765272473422405635910416803702484472183715808316289682381693829662686515400835600835365617661549724387060029928841114340344022796107441002226162026092036830173987335795922302976517449581494430634823080901206820243337760648212969352538651475158
    else:
        cosθon2 = np.cos(θ/2)
        sinθon2 = np.sin(θ/2)
    
    #And some exact values for phi:


    
    if φ == np.pi:
        expterm = -1
    elif φ == 0:
        expterm = 1
    elif φ == 2*np.pi:
        expterm = 1
    elif φ == np.pi/2:
        expterm = 1j
    elif φ == 3*np.pi/2:
        expterm = -1j
    else:
        expterm = np.exp(1j*φ)

    a = cosθon2
    b = expterm * sinθon2

    return a,b

def calcLogicalAlphaBeta(traj):

    aLeqn = contenta[traj] # This is the equation for alphaL (in terms of alpha (a) and beta (b) physical corresponding to the trajectory 
    bLeqn = contentb[traj] 
    αLprime = eval(aLeqn) # This subs in a and b physical as calculated by giveMoreExactValues for this theta and phi
    βLprime = eval(bLeqn)
    norm = np.sqrt(abs(αLprime)**2 + abs(βLprime)**2)
    flag = False
    if norm == 0:
        # print("      αLprime = ",αLprime)
        # print("      βLprime = ",βLprime)
        # print("      Unreachable trajectory - indicates error")
        flag = True
        αL = 0
        βL = 0     
    else:
        αL = αLprime/norm
        βL = βLprime/norm
    return αL, βL, flag

def calcLogicalCoords(αL,βL):

    # Converts an α and β from α|0〉+ β|1〉to find 
    # θ and φ with the state in the form cos(θ/2)|0〉+ e^(iφ)sin(θ/2)|1〉
    # Then finds the spherical coords x,y,z to plot on qutip bloch sphere.
    if αL == βL == 0:
        print("Unreachable trajectory")
        sys.exit(1)

    # Now just a big chunk from findlogicalcoords.py about converting this aL and bL 
    # to logical theta, logical phi and x,y,z:
    
    aLr = αL.real
    aLi = αL.imag

    r_alpha = math.sqrt((aLr**2) + (aLi**2))
    if r_alpha >  1:
        print("r_alpha = ",r_alpha,", rounded to 1")
        r_alpha = 1

    theta = 2 * np.arccos(r_alpha) #THES ES LOGICAL THETA!!

    #Manually set some values to avoid numerical error.
    #If logical theta is 0, for example, then the logical coordinate is just (x,y,z)=(0,0,1).
    #Problem arose with this though where unreachable trajectories (aL = bL = 0) where being
    #plotted because their theta = 0. I wonder if there are any other problems?

    if theta == 0 or theta == 2*np.pi:
        x = 0
        y = 0
        z = 1
        phi = 0

    elif theta == np.pi:
        x = 0
        y = 0
        z = -1
        phi = 0
    
    else:

        #Now to figure out logical phi, via each θ from aL and bL in polar coordinates
        # i.e. aL = (r_a)e^iθ_1 , bL = (r_b)e^iθ_2 , φ_L = θ_2 - θ_1

        if aLr >= 0 and aLi >= 0:
            aL_theta = math.atan(abs(aLi)/abs(aLr))
        elif aLr < 0 and aLi >= 0:
            aL_theta = np.pi - math.atan(abs(aLi)/abs(aLr))
        elif aLr < 0 and aLi < 0:
            aL_theta = np.pi + math.atan(abs(aLi)/abs(aLr))
        elif aLr >= 0 and aLi < 0:
            aL_theta = 2*np.pi - math.atan(abs(aLi)/abs(aLr))
        elif aLr == 0 and aLi > 0:
            aL_theta = np.pi/2
        elif aLr == 0 and aLi < 0:
            aL_theta = 3*np.pi/2
        else:
            print("Didn't account for this αL = ",αL," in finding θ_L so have skipped this trajectory")
            print("aLi = ",aLi)
            print("aLr = ",aLr)
            aL_theta = 0
            filea = open("aL bugs, φ = {}π , θ = {}π.txt".format(φ/np.pi,θ/np.pi),"a")
            filea.write("Trajectory = ")
            filea.write(str(traj))
            filea.write("\n")
            filea.write("aLi = ")
            filea.write(str(aLi))
            filea.write("\n")
            filea.write("aLr = ")
            filea.write(str(aLr))
            filea.write("\n")
            filea.close()
            error = True

        bLr = βL.real
        bLi = βL.imag

        if bLr > 0 and bLi >= 0:
            bL_theta = math.atan(abs(bLi)/abs(bLr))
        elif bLr < 0 and bLi >= 0:
            bL_theta = np.pi - math.atan(abs(bLi)/abs(bLr))
        elif bLr < 0 and bLi < 0:
            bL_theta = np.pi + math.atan(abs(bLi)/abs(bLr))
        elif bLr > 0 and bLi < 0:
            bL_theta = 2*np.pi - math.atan(abs(bLi)/abs(bLr))
        elif bLr == 0 and bLi > 0:
            bL_theta = np.pi/2
        elif bLr == 0 and bLi < 0:
            bL_theta = 3*np.pi/2
        elif bLr == 0 and bLi ==0:
            bL_theta = 0
        else:
            print("Didn't account for this bL = ",βL,"so have skipped this trajectory")
            print("bLi = ",bLi)
            print("bLr = ",bLr)
            bL_theta = 0
            fileb = open("bL bugs, φ = {}π , θ = {}π.txt".format(phi/np.pi,th/np.pi),"a")
            fileb.write("Trajectory = ")
            fileb.write(str(traj))
            fileb.write("\n")
            fileb.write("bLi = ")
            fileb.write(str(bLi))
            fileb.write("\n")
            fileb.write("bLr = ")
            fileb.write(str(bLr))
            fileb.write("\n")
            fileb.close()
            error = True

    # print("φ = ",φ/np.pi,"π , θ = ",θ/np.pi,"π")

        # r_beta = math.sqrt((bLr**2) + (bLi**2))   #not used

        # use global phase to get a real only value for amplitude associated with state |0> on bloch sphere
        phi = bL_theta - aL_theta #Want 0 ≤ ph < 2π

        #The current range that it's producing is 0 < th <= π and -2π <= phi <= 2π
        #Convert to domains for Rabi experiment:
            # -π/2 ≤ ph < π/2  (visually for great circles near XZ plane this makes more sense, rather than using 0 <= phi < π and having points with minutely negative y's being given a theta value of theta = 2π - theta on the Rabi curve)
            # 0 ≤ th < 2π (Rabi curve is |a_L|^2 vs. theta so want 0 ≤ th < 2π)
        pi = np.pi
        if phi == 2*np.pi or phi == -2*np.pi:
            phi = 0 
        if -2*np.pi < phi < -np.pi/2:
            phi = 2*np.pi + phi 
            #no need to change θ 
            #should now have -π/2 ≤ φ ≤ 2π 
        if 3*np.pi/2 <= phi < 2*np.pi:
            phi = phi - 2*np.pi
            #should now have -π/2 ≤ φ < 3π/2  
        if -np.pi/2 <= phi < np.pi/2:
            pass
        if np.pi/2 <= phi <= np.pi: #2nd quadrant inclusive
            phi = phi - np.pi 
            #this moves it from 2nd quadrant to -π/2 ≤ φ ≤ 0 
            theta = 2*np.pi - theta #reach the same point with an increased theta
        if np.pi < phi < 3*np.pi/2 :
            phi = phi - np.pi
            theta = 2*np.pi - theta
            #should now have -π/2 ≤ φ < π/2  
        if phi < -np.pi/2 or phi >= np.pi/2:
            print("ermagerd, φ out of expected domain, φ = ",phi/np.pi,"π")

        x = math.sin(theta)*math.cos(phi)
        y = math.sin(theta)*math.sin(phi)
        z = math.cos(theta)

    phiL = phi
    thetaL = theta

    return thetaL, phiL, x,y,z


def rainbow_color_stops(n, end):
	return [ hls_to_rgb((end * i/(n-1)), 0.5, 1) for i in range(n) ]

def group_by_theta(trajectorycounts,logicalzeros,thetaLarray_in_units_of_pi, round_to_nearest):
    
    temp_thetaLarray = np.copy(thetaLarray_in_units_of_pi)
    
    # Make new thetaLarray with thetas rounded to nearest round_to_nearest (e.g. 0.05)
    for i in range(len(temp_thetaLarray)):
        theta = temp_thetaLarray[i]
        if not np.isnan(theta):
            rounded_theta = round(round(theta / round_to_nearest) * round_to_nearest, 6)
        else:
            rounded_theta = np.nan
        
        temp_thetaLarray[i] = rounded_theta

    # This function sums the trajectorycounts and logicalzerocount for different trajectories under the same theta (if they have the same theta)
    duplicates = defaultdict(list)
    # create an enumerate object of the array (puts the index in front of each entry)
    enumerated_array = enumerate(temp_thetaLarray)
    # iterate over positions and numbers simultaneously (each count up in i also counts up in thetaL)
    for i, thetaL in enumerated_array:
        # accumulate positions to the same number:
        duplicates[thetaL].append(i)
    theta_dict = {key: value for key, value in duplicates.items()}

    newthetas = list(theta_dict.keys())
    positionslist = list(theta_dict.values())

    newcounts = np.empty(len(newthetas))
    newcounts[:] = 0

    newprobs = np.empty(len(newthetas))
    newprobs[:] = np.nan


    # For each theta , group (sum) its trajectory count and logical zero count

    for i in range(len(newthetas)):
        theta_positions = positionslist[i]
        trajectorycountsum = np.sum(trajectorycounts[theta_positions])
        logical0sum        = np.sum(logicalzeros[theta_positions])
        newcounts[i]       = trajectorycountsum

        with np.errstate(divide='ignore', invalid='ignore'): # (ignore divide by 0 warning (traj never occurred))
            newprobs[i] = logical0sum/trajectorycountsum


    newthetas = np.array(newthetas) # convert to numpy array
    newcounts = np.array(newcounts)
    
    return newthetas, newprobs, newcounts



# make sure the angles entered here are exactly as were entered to create the data (next step is simply add it to the data then just read it off here)

visibilities = []
sigmas = []



ps = [0, 0.001, 0.003]

dist = 2
rotated = False
phicoef = 0
thetacoef = 0.25
numsweeps = 2
round_to_nearest  =  0.025 # This controls the grouping / binning of theta because 'equal' thetas are grouped
cutoffcount = 200 # how many times a theta needs to be landed in to be plotted.





for p_error in ps:

    if rotated == True:
        qubits = dist ** 2 + dist ** 2 - 1
        extra = 'rotated'
    else:
        qubits = 2 * (dist ** 2 + (dist - 1) ** 2) - 1
        extra = ''


    φ = phicoef * np.pi  
    θ = thetacoef * np.pi
    n = numsweeps
    d = dist
    p = p_error



    print(f"d{dist}{extra}, ","φ = ",φ/np.pi,"π , θ = ",θ/np.pi,"π , p = ",p_error)

    ## When started including number of qubits (which I should just leave as now, when I wasn't I was re-using a single check qubit, didn't have final detectors, I think didn't have TI errors etc.)
    # name  = f"d{dist}{extra}_{qubits}q_p{p_error:.4f}_theta{thetacoef:.3f}π_phi{phicoef:.3f}π_sweeps{numsweeps}"

    # Before started to include qubit count: 
    name  = f"d{dist}{extra}_p{p_error:.4f}_theta{thetacoef:.3f}π_phi{phicoef:.3f}π_sweeps{numsweeps}"

    file = open(f"Results/data/combine_{name}.dat","r") 

    lines = file.readlines()


    start = time.time()
    debut = time.process_time()




    # The structure of the data file is:
    #                                                     line(s):
    # Stabiliser measurements:                              0
    # (num_sweeps lines of stab measurements)               1 to n   
    # Detection events:                                     n + 1
    # (num_sweeps-1) lines of detection events              2n 
    # At least one detection / no detections                2n + 1
    # |1>_L / |0>_L                                         2n + 2
    # (empty line)                                          2n + 3

    # => There is 2n + 4 lines per block (a single sample of a rabi experiment), first line is 0-th line, last is (2n + 3)th line

    lines_per_block = 2 * n + 4
    num_blocks = round(len(lines)/lines_per_block)
    samples = num_blocks
    n_digits = math.floor(math.log10(samples)+1)


    # Open these files w/ eqns for α_L and β_L created with "ant-transversal analytical D3 v5.nb"
    if dist == 3 and rotated == False:
        filea = open("aL_D3.txt","r") 
        fileb = open("bL_D3.txt","r")
    elif dist == 2 and rotated == False:
        filea = open("aL_D2_unrotated.txt","r") 
        fileb = open("bL_D2_unrotated.txt","r")
    elif dist == 2 and rotated == True:
        filea = open("aL_D2_rotated.txt","r") 
        fileb = open("bL_D2_rotated.txt","r")
    elif dist == 3 and rotated == True:
        filea = open("aL_D3_rotated.txt","r") 
        fileb = open("bL_D3_rotated.txt","r")


    contenta = filea.readlines()
    contentb = fileb.readlines()
    filea.close()
    fileb.close()

    a,b = giveMoreExactValues(θ,φ)

    dotsize_analytical = 10  # (for scatter plot)
    dotsize_simulation = 10  #(for scatter plot)

    # Set up the Rabi experiment

    nq = dist**2 + (dist-1)**2  # number of data qubits (unrotated surface code)
    ns = nq - 1                 # number of stabilisers
    nt = 2**ns                  # number of trajectories

    colours = rainbow_color_stops(nt,0.9)

    trajectorycounts = np.zeros(2**ns, dtype = int)   # INT IS A 64 BIT INTEGER. Will only result in SILENT OVERFLOW IF GET TO 2^63 ( ~ 10^19)
    logicalzeros = np.zeros(2**ns, dtype = int)
    thetaLarray_in_units_of_pi = np.empty(2**ns)
    thetaLarray_in_units_of_pi[:] = np.nan
    analyticalprobarray = np.empty(2**ns)
    analyticalprobarray[:] = np.nan


    xLp = np.array([])
    yLp = np.array([])
    zLp = np.array([])

    ### Let's start running the memory experiment (in d3sim_v2) and post-select for ones which saw no errors:

    n_selected = 0  # count amount that are post-selected

    for k in range (num_blocks):   

        # extract the line which says if there were any detection events:
        the_line = 2*n + 1 + k * lines_per_block
        any_detections = lines[the_line].strip("\n") # strip removes the \n symbol from each line

        # Begin post-selection:
        # print(any_detections)
        if "At" in any_detections:
            # don't post-select this run as it says "At least one detection"
            continue
        elif any_detections == "No detections":
            pass
        else:
            raise ValueError(f"Mismatch in data, expected line {the_line + 1} to be detection event statement. Check this line in file Results/data/combine_{name}.dat or make sure you have the correct number of sweeps\n")
            sys.exit()


        
        traj_binary = lines[1 + k*lines_per_block].strip("\n")
        traj = int(traj_binary,2)
        
        
        trajectorycounts[traj] += 1 # adds 1 to relevant trajectory count, is keeping count of how many times each trajectory appears.

        # For the trajectory from each sample, I will need its corresponding thetaL to later plot the rabi curve. As my method of finding thetaL requires finding x,y,z in the Bloch sphere anyway, I am also going to find each trajectory's, as it arrives, logical bloch sphere coordinates. Furthermore I will save its |αL|^2 vs. thetaL to build up the analytical rabci curve. These calculations will only be done once for each trajectory.

        ZL_measurement_result = lines[2*n+2 + k*lines_per_block].strip("\n")
        # print(ZL_measurement_result, end = '\r')

        if trajectorycounts[traj] >= 2: # (trajectory has been landed in before)
            n_selected += 1
            # print("Trajectory = ",str(traj).zfill(4),", count = ",str(trajectorycounts[traj]).zfill(1 + round(n_digits/2)),", sample = ", str(k).zfill(n_digits) ,end = '\r')

            print("sample = ", str(k).zfill(n_digits) ,end = '\r')


            if '0' in ZL_measurement_result:
                logicalzeros[traj] += 1 # adds 1 to count of logicalzeros at index corresponding to traj.
            continue 

        # Else, it's the first time landed in so need to calculate logical coords (and check that it is possible to land in this trajectory) before adding to trajectory count

        αL, βL, flag = calcLogicalAlphaBeta(traj)
        
        if flag == True:
            
            # an unreachable trajectory (given initial theta and phi) was reached by the simulation, indicating an error in the very first syndrome
            # print("casting unreachable trajectory (indicating error) into the fire")
            
            trajectorycounts[traj] = 0 # reset that trajectory's count
            # alternatively could keep a record of all the unreachable trajectories which are appearing and not re-calculate that they are unreachable every time, however I will add this later only if it will save a substantial amount of comp. time.
            continue # go to next iteration of rabi experiment coz this one's errored
        
        # Is a reachable trajectory so add to count:
        analyticalprobarray[traj] = abs(αL)**2
        n_selected += 1
        # print("Trajectory = ",str(traj).zfill(4),", count = ",str(trajectorycounts[traj]).zfill(round(n_digits/2)),", sample = ", str(k).zfill(n_digits) ,end = '\r')

        print("sample = ", str(k).zfill(n_digits) ,end = '\r')

        if '0' in ZL_measurement_result:
            logicalzeros[traj] += 1 # adds 1 to count of logicalzeros at index corresponding to traj.

        # Now calc. position on logical bloch sphere:
        thetaL,phiL,xL,yL,zL = calcLogicalCoords(αL,βL) # number of decimal places to round each thetaL to. This controls the grouping / binning of theta because 'equal' thetas are grouped
 #50w many times a theta needs to be landed in to be plotted.

        #Save analytical thetaL for trajectory spat out by d3sim:
        thetaLarray_in_units_of_pi[traj] = round(thetaL/np.pi, 5)  # (will be plotted in units of π so am dividing by pi here)

        # save the points (these will be in order they appeared, not in trajectory order)
        xLp = np.append(xLp,[xL])  # define new array as old array with xL appended. (unlike appending to lists)
        yLp = np.append(yLp,[yL])
        zLp = np.append(zLp,[zL])

    if n_selected == 0:
        print("No post-selected runs")
        continue


    # Above for loop has created:
    # - trajectorycounts: how many times simulation landed in each trajectory w no detections
    # - logicalzeros: how many times --> ︱0 〉_L for each traj. given no detections 
    # - thetaLarray_in_units_of_pi and analyticalprobarray, ordered by trajectory with analytical values for thetaL (in units of π) and abs(α)^2 for the trajectories which appeared in the simulation
    # - x,y,z points (in order they appeared in simulation) for visualising the analytical trajectories on the Bloch sphere

    # Calculate and save simulated probabilities:
    with np.errstate(divide='ignore', invalid='ignore'):  #(ignore divide by zero warning, which occurs when a trajctory was never landed in - scatter plot wil ignore those points anyway)
        problogical0 = logicalzeros/trajectorycounts
        trajprobs = trajectorycounts/n_selected   # creates list w the probs of landing in each traj., given no detection events

    # Group same values of theta:
    groupedthetas,groupedprobs, groupedcounts = group_by_theta(trajectorycounts,logicalzeros,thetaLarray_in_units_of_pi, round_to_nearest)


    thetaL_probs = groupedcounts/n_selected # instead of prob of each trajectory, this is prob of a particular (rounded to nearest round_to_nearest) theta




    # identifier = id(groupedthetas) # just getting something unique from this run of the python file to identify the saved files

    # save processed data:
    np.savez_compressed(f"Results/processed data/{name}, post-selected {n_selected} of {samples}", 
    d = dist, phicoef = phicoef, thetacoef = thetacoef, p = p_error, samples = samples, n_selected = n_selected, xLp = xLp, yLp = yLp, zLp = zLp, trajcounts = trajectorycounts, trajprobs = trajprobs, problogical0 = problogical0, analyticalprobarray = analyticalprobarray, thetaLarray_in_units_of_pi = thetaLarray_in_units_of_pi, groupedthetas = groupedthetas, groupedcounts = groupedcounts, groupedprobs = groupedprobs, thetaL_probs = thetaL_probs,  numsweeps = numsweeps)

    # for i in range(len(thetaL_probs)):
    #     thetaL = thetaLarray_in_units_of_pi[i]
    #     if np.isnan(thetaL):
    #         continue
    #     else:
    #         print(f"θL = {thetaL}, prob = {thetaL_probs[i]}")
    


    # for thetaL in thetaLarray_in_units_of_pi:
    #     print(f"θL = {thetaL}")

    ### Plotter code

    # # Plot analytical values of trajectories that appeared in the simulation
    # x = np.arange(0,2*np.pi,0.01*np.pi)   # start,stop,step
    # y = (np.cos(x/2))**2 
    # plt.plot(x/np.pi,y, c = 'C0',linewidth = 0.5)    #the cos^2 curve
    # plt.xlabel('logical θ (π)')
    # plt.ylabel('P(0 logical)')
    # plt.title('φ = {}π, θ = {}π, p = {}, (samples = {}, post-select = {}) analytical'.format(format(φ/np.pi, '.3f'),format(θ/np.pi, '.3f'),p_error,num_blocks,n_selected))

    # # add analytical values of trajectories which appeared in simulated experiment:
    # xscat = thetaLarray_in_units_of_pi
    # yscat = analyticalprobarray
    # plt.scatter(xscat,yscat, s = dotsize_analytical, color = colours[traj])
    # plt.savefig(f"Results/rabi curves/{name}_analytical.pdf")
    # plt.clf()
    # plt.close()





    # Bloch sphere analytical graph (visualising the analtical values on bloch sphere)
    B = qutip.Bloch()
    B.figsize = [5,6.2]
    B.make_sphere()
    B.zlabel = ["φ = {}π  , θ = {}π \n ∣0⟩ᴸ".format(format(phicoef, '.2f'),format(thetacoef, '.2f')),'  ∣1⟩ᴸ'] 
    B.zlpos = [1.3,-1.25]
    pnts = [xLp, yLp, zLp]
    B.point_size = [15]
    B.point_marker = ["o"]
    # B.point_color = ['#%02x%02x%02x' % (int(r*255), int(g*255), int(b*255)) for r,g,b in colours]
    B.add_points(pnts,'m')
    B.render()
    B.fig.savefig(f"Results/bloch spheres/{name}, post-select {n_selected} of {samples}.pdf")
    B.fig.savefig(f"Results/bloch spheres/output.pdf")


    # Plot Rabi curve with results from simulation


    plt.clf()    #get rid of the analytical points (saved under curve - analytical)
    plt.close()

    # First delete any entries that were arrived at less times than 'cutoff':
    mask = groupedcounts >= cutoffcount
    groupedthetas = groupedthetas[mask]
    groupedcounts = groupedcounts[mask]
    groupedprobs = groupedprobs[mask]



    x = groupedthetas
    y = groupedprobs


    V = 0

    def form(theta, V):
        return 0.5 + (V / 2) * np.cos(np.pi * theta) # 0.5 + 0.5cosθ is usual Rabi curve. 

    if len(y) != 0:

        param, covariance = optimize.curve_fit(form, x, y, [1])

        V = param[0]
        sig = np.sqrt(covariance[0, 0])
    
    else:
        V = 0
        sig = 0

    print(f"V = {V}")
    print(f"σ = {sig}")

    visibilities.append(V)
    sigmas.append(sig)

    with open(f"Results/visibilities/text_files/d{d}{extra}_{numsweeps}sweeps_visibility.txt", "a") as f:
        f.write(f"p = {p}, V = {V}, sig = {sig}\n")

    # Plot the rabi curve:
    plt.scatter(x, y, label='data', s = dotsize_simulation, zorder = 2)


    # Plot the fit:
    x_sort = np.linspace(0, 2, 500)
    y_fit = 0.5 + (V / 2) * np.cos(np.pi * x_sort)

    plt.plot(x_sort, y_fit, label='fit', c = 'magenta', linewidth = 1.5, zorder = 3)

    # Plot the ideal rabi curve:
    # a = np.arange(0,2*np.pi,0.01*np.pi)   # start,stop,step; setting up a cos^2 curve to plot points over / compare against 
    # b = (np.cos(a/2))**2 
    # plt.plot(a / np.pi, b, c = 'C0', linewidth = 1.5, zorder = 1)   


    buf = 0.05
    plt.xlim(-buf, 2 + buf)
    plt.ylim(-buf, 1 + buf)
    plt.grid()

    plt.xlabel(r'$θ_L$ (π)')
    plt.ylabel(r'P($|0\rangle_L$)')
    plt.title('d{}{}, p = {}, φ = {}π, θ = {}π, r = {}, V = {}'.format(d, extra, round(p,6), format(phicoef, '.3f'),format(thetacoef, '.3f'), numsweeps, format(V, '.2f')))


    plt.legend(['data','fit','ideal'],loc = 'best')    #gives a legend to whichever ones you've labelled

    plt.savefig(f"Results/rabi curves/{name}, post-select {n_selected} of {samples}.pdf")
    plt.savefig(f"Results/rabi curves/output.pdf")

    plt.clf()
    plt.close()


    ## End of plotter code 

    cputime = (time.process_time() - debut)
    executiontime = (time.time() - start)
    print("")
    print("")
    print("CPU time = ",str(cputime),"s")
    print("Real time = ",str(executiontime),"s")

# Plot the visibility curve from ps process here 

if len(ps) > 1 and n_selected > 0:
    plt.grid(True)
    # plt.errorbar(ps, visibilities, yerr=sigmas, fmt='o', capsize=5, ecolor='red', markerfacecolor='blue')
    plt.scatter(ps, visibilities)
    plt.xlabel('p')
    plt.ylabel('Visibility')
    plt.title(f'd{d} {extra} Rabi curve visibility versus error rate $p$')
    # plt.xlim(-0.002, 0.022)
    plt.ylim(0.6, 1.1)

    
    plt.savefig(f"Results/visibilities/plots/d{dist}{extra}_{qubits}q_theta{thetacoef:.3f}π_phi{phicoef:.3f}π_sweeps{numsweeps}.pdf")
    plt.clf()