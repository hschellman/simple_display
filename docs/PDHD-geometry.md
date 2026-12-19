https://wiki.dunescience.org/wiki/ProtoDUNE-HD_Geometry


Installation Label	Geographical Name	Offline TPC Set	Active TPC (Cathode-facing)	Cryostat TPC (Wall-facing)	Location (x side)	Longitudinal Position (z)	Offline Channel Range
APA 1	APA_P02SU	TPS 0	TPC 1	TPC 0	Beam-Right (-x, South)	Upstream (0 – 230 cm)	0 – 2559
APA 3	APA_P02NL	TPS 1	TPC 2	TPC 3	Beam-Left (+x, North)	Upstream (0 – 230 cm)	2560 – 5119
APA 2	APA_P01SU	TPS 2	TPC 5	TPC 4	Beam-Right (-x, South)	Downstream (230 – 460 cm)	5120 – 7679
APA 4	APA_P01NL	TPS 3	TPC 6	TPC 7	Beam-Left (+x, North)	Downstream (230 – 460 cm)	7680 – 10239

• Quick Index Formula: Because channels are numbered contiguously by TPS, you can map any offline channel ID to its offline APA (TPS) using integer division: TPS = channel / 2560 .
• Geographical Naming (APA_P[nn][N,S][U,L]): P = ProtoDUNE, 01/02 = row number (02 is upstream, 01 is downstream), N/S = North (+x, Jura) vs. South (-x, Salève), and U/L = Upper vs. Lower (referring to installation orientation; all 4 APAs in NP04 hang upright).

First pass at "z" calculation

Each APA has collection plane wires going from 

  TOP of APA, viewed from TOP

    FEMB20               FEMB11
                                           x
        400 .-----------> 799            
            |                              ^
       1599 |  <--------. 1200             |
            |           |                  | 
       2080 |  z2 ----> | 2559             '----> z
            |           |
            |           |
            |           |
       1600 |  z1 ----> | 2079
            |           |                 Beam ----->  
        800 |  v -------' 1199
            |
        399 '---------- u    0   

    FEMB01                FEMB10

### First pass at "z" calculation

```
       z1 = APAedgeZ + (Channel%2560 - 1600) * wire_pitch 
       z2 = APAedgeZ + (Channel%2560 - 2080) * wire_pitch (channels 2080-2559)

       x1 = APAcenterX - (time)*cm/tick   (channels 1600-2079)
       x2 = APAcenterX + (time)*cm/tic  (channels 2080-2559)
```
       If the cathode is at zero in X and the upstream edge is z = 0

APA number below is channel/2560 - not the physical device #

| APA     |  description         |  APAedgeZ  | APAcenterX |
| :------ | :------------------: | ---------: | ---------: |
| 0       | upstream - right     |   0 cm     | -360 cm    |
| 1       | upstream - left      |   0 cm     | +360 cm    |
| 2       | dwn - right          | 230 cm     | -360 cm    |
| 3       | dwn - left           | 230 cm     | +360 cm    |

