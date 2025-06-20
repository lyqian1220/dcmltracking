# Read and plot event start time with pybes3
import uproot
import pybes3 as p3
p3.wrap_uproot()
f = uproot.open("/besfs5/groups/dqa/7.1.3.a/PhysMC/eFrmJpsi-1.rtraw")
evt = f["Event"]
evt.show(name_width=40)