import numpy as np



def pickini(ml, ini, vini):

    a, b = ml.shape

    chazhi = np.ones((b, 1))

    idx = np.zeros(b)

    idx[ini] = vini

    

    # 左侧处理

    lomax1 = findpeaks(ml[:, ini])[0]

    for ixml in range(ini-1, 0, -1):

        lomax2 = findpeaks(ml[:, ixml])[0]

        m = len(lomax1)

        if lomax2.size > 0:

            n = len(lomax2)

            cost = np.full((m, n), np.nan)

            for i in range(m):

                for j in range(n):

                    cost[i, j] = abs(lomax1[i] - lomax2[j])

            lj1 = np.zeros(m)

            lj2 = np.zeros(n)

            for i in range(m):

                lj1[i] = np.argmin(cost[i, :])

            for j in range(n):

                lj2[j] = np.argmin(cost[:, j])

            ljj1 = np.zeros(m)

            ljj2 = np.zeros(n)

            for i in range(m):

                if lj2[int(lj1[i])] == i:

                    ljj1[i] = lj1[i]

            for j in range(n):

                if lj1[int(lj2[j])] == j:

                    ljj2[j] = lj2[j]

            ljj1 = ljj1[ljj1 != 0]

            ljj2 = ljj2[ljj2 != 0]

            ind1 = np.where(lomax1[ljj2.astype(int)] == idx[ixml+1])[0]

            if ind1.size > 0:

                idx[ixml] = lomax2[int(ljj1[ind1[0]])]

                lomax1 = lomax2

            else:

                chazhi[:ixml+1] = 0

                break

        else:

            chazhi[:ixml+1] = 0

            break

    

    # 右侧处理

    lomax1 = findpeaks(ml[:, ini])[0]

    for ixml in range(ini+1, b):

        lomax2 = findpeaks(ml[:, ixml])[0]

        m = len(lomax1)

        if lomax2.size > 0:

            n = len(lomax2)

            cost = np.full((m, n), np.nan)

            for i in range(m):

                for j in range(n):

                    cost[i, j] = abs(lomax1[i] - lomax2[j])

            lj1 = np.zeros(m)

            lj2 = np.zeros(n)

            for i in range(m):

                lj1[i] = np.argmin(cost[i, :])

            for j in range(n):

                lj2[j] = np.argmin(cost[:, j])

            ljj1 = np.zeros(m)

            ljj2 = np.zeros(n)

            for i in range(m):

                if lj2[int(lj1[i])] == i:

                    ljj1[i] = lj1[i]

            for j in range(n):

                if lj1[int(lj2[j])] == j:

                    ljj2[j] = lj2[j]

            ljj1 = ljj1[ljj1 != 0]

            ljj2 = ljj2[ljj2 != 0]

            ind1 = np.where(lomax1[ljj2.astype(int)] == idx[ixml-1])[0]

            if ind1.size > 0:

                idx[ixml] = lomax2[int(ljj1[ind1[0]])]

                lomax1 = lomax2

            else:

                chazhi[ixml:] = 0

                break

        else:

            chazhi[ixml:] = 0

            break

    

    que = np.where(chazhi == 1)[0]

    return idx, que