
# Program Simulasi Digesti Enzim Restriksi EcoRI dan Pita Elektroforesis Gel

import math
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle


# Fungsi untuk memeriksa urutan DNA
def ValidasiDNA(DNA):
    basa_diperbolehkan = "ATGC"

    if len(DNA) == 0:
        return False

    for basa in DNA:
        if basa not in basa_diperbolehkan:
            return False

    return True


# Fungsi mencari posisi pemotongan EcoRI
def CariPosisiPotong(DNA):
    situs = "GAATTC"
    posisi = []

    for i in range(len(DNA) - len(situs) + 1):
        if DNA[i:i + len(situs)] == situs:
            posisi.append(i + 1)

    return posisi


# Fungsi membagi DNA menjadi beberapa fragmen
def BuatFragmen(DNA, posisi_potong):
    fragmen = []
    awal = 0

    for posisi in posisi_potong:
        fragmen.append(DNA[awal:posisi])
        awal = posisi

    fragmen.append(DNA[awal:])

    return fragmen


# Fungsi menghitung ukuran setiap fragmen
def HitungUkuran(fragmen_DNA):
    ukuran = []

    for i in range(len(fragmen_DNA)):
        ukuran.append(len(fragmen_DNA[i]))

    return ukuran


# Fungsi menentukan posisi pita berdasarkan ukuran DNA
def TentukanPosisiPita(ukuran_fragmen, ukuran_min, ukuran_max):
    posisi = []
    y_bawah = 1.5
    y_atas = 8.0

    for ukuran in ukuran_fragmen:
        if ukuran_max == ukuran_min:
            posisi_sementara = (y_bawah + y_atas) / 2
        else:
            bagian = (
                (math.log10(ukuran) - math.log10(ukuran_min))
                / (math.log10(ukuran_max) - math.log10(ukuran_min))
            )

            posisi_sementara = y_bawah + bagian * (y_atas - y_bawah)

        posisi.append(posisi_sementara)

    return posisi


# Prosedur menampilkan hasil elektroforesis gel
def TampilkanGel(ukuran_fragmen, posisi_fragmen,
                 ukuran_ladder, posisi_ladder):

    fig, ax = plt.subplots(figsize=(8, 7))

    # Menggambar bidang gel
    gel = Rectangle((1.5, 1.0), 7.0, 8.0,
                    fill=False, linewidth=2)
    ax.add_patch(gel)

    x_ladder = 3.5
    x_sampel = 6.5

    # Menggambar sumur DNA
    sumur_ladder = Rectangle(
        (x_ladder - 0.55, 8.55), 1.1, 0.3, fill=False
    )
    sumur_sampel = Rectangle(
        (x_sampel - 0.55, 8.55), 1.1, 0.3, fill=False
    )

    ax.add_patch(sumur_ladder)
    ax.add_patch(sumur_sampel)

    ax.text(x_ladder, 9.15, "DNA Ladder", ha="center")
    ax.text(x_sampel, 9.15, "Sampel DNA", ha="center")

    # Menggambar pita DNA ladder
    for i in range(len(ukuran_ladder)):
        y = posisi_ladder[i]

        ax.hlines(
            y, x_ladder - 0.45,
            x_ladder + 0.45, linewidth=3
        )

        ax.text(
            x_ladder + 0.65, y,
            str(ukuran_ladder[i]) + " bp",
            va="center"
        )

    # Menggambar pita hasil pemotongan DNA
    for i in range(len(ukuran_fragmen)):
        y = posisi_fragmen[i]

        ax.hlines(
            y, x_sampel - 0.45,
            x_sampel + 0.45, linewidth=3
        )

    ax.set_xlim(1.0, 9.0)
    ax.set_ylim(0.8, 9.7)
    ax.set_xticks([])
    ax.set_yticks([])

    ax.set_title("Simulasi Elektroforesis Gel DNA")
    ax.set_ylabel(
        "Arah migrasi DNA (semakin ke bawah, semakin jauh)"
    )

    ax.set_frame_on(False)

    plt.tight_layout()
    plt.show()


# PROGRAM UTAMA
def Main():

    print("=== SIMULASI DIGESTI ENZIM RESTRIKSI EcoRI ===")

    username = input("Masukkan username: ")
    print("Selamat datang,", username)
   
    ulang = "ya"

    while ulang == "ya":
        DNA = input("Masukkan urutan DNA (A, T, G, C): ")
        DNA = "".join(DNA.split()).upper()

        if not ValidasiDNA(DNA):
            print("Situs tidak ditemukan. Masukkan basa A, T, G, dan C.")
        else:
            print("\nUrutan DNA:", DNA)
            posisi_potong = CariPosisiPotong(DNA)

            if len(posisi_potong) == 0:
                print("Situs pengenalan EcoRI (GAATTC) tidak ditemukan.")
            else:
                print("Situs pengenalan EcoRI ditemukan.")
                print("Posisi pemotongan (setelah basa ke-):", posisi_potong)

            fragmen_DNA = BuatFragmen(DNA, posisi_potong)
            ukuran_fragmen = HitungUkuran(fragmen_DNA)

            print("\nJumlah fragmen DNA:", len(fragmen_DNA))
            print("Ukuran fragmen DNA:")

            for i in range(len(ukuran_fragmen)):
                print("Fragmen", i + 1, ":", ukuran_fragmen[i], "bp")

            ukuran_ladder = [1000, 700, 500, 300, 100]
            semua_ukuran = ukuran_fragmen + ukuran_ladder
            ukuran_min = min(semua_ukuran)
            ukuran_max = max(semua_ukuran)

            posisi_pita = TentukanPosisiPita(
                ukuran_fragmen, ukuran_min, ukuran_max
            )
            posisi_ladder = TentukanPosisiPita(
                ukuran_ladder, ukuran_min, ukuran_max
            )

            print("\nMenampilkan simulasi elektroforesis gel...")
            TampilkanGel(
                ukuran_fragmen, posisi_pita,
                ukuran_ladder, posisi_ladder
            )

        ulang = input("\nApakah masih mau input DNA lagi? (ya/tidak): ")
        ulang = ulang.lower()

        print("\nTerima kasih sudah menggunakan program ini!")

if __name__ == "__main__":
    Main()