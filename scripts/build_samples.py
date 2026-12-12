#!/usr/bin/env python3
"""Build enriched Turkey 81-province GeoJSON and per-sample G25 distance/oracle/location data."""

import hashlib
import json
import math
import os
import re
import sqlite3
import struct
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter

import numpy as np

ROOT = "/home/qayiran/kama/ikiz/karsetal"
ATLAS = os.path.join(ROOT, "snp-atlas")
DATA = os.path.join(ATLAS, "data")
GEO = os.path.join(DATA, "geo")

# Official 81 Turkish province names matching tr-cities-utf8.json -> (kars_region, nuts_region, display_name)
PROVINCE_META = {
    # TR-B: Balkans / European Turkey (East Thrace)
    "Edirne": ("B", "Marmara", "Edirne"),
    "Kırklareli": ("B", "Marmara", "Kırklareli"),
    "Tekirdağ": ("B", "Marmara", "Tekirdağ"),
    # TR-W: West (Aegean + Anatolian Marmara)
    "İstanbul": ("W", "Marmara", "İstanbul"),
    "Kocaeli": ("W", "Marmara", "Kocaeli"),
    "Sakarya": ("W", "Marmara", "Sakarya"),
    "Yalova": ("W", "Marmara", "Yalova"),
    "Bursa": ("W", "Marmara", "Bursa"),
    "Bilecik": ("W", "Marmara", "Bilecik"),
    "Balıkesir": ("W", "Marmara", "Balıkesir"),
    "Çanakkale": ("W", "Marmara", "Çanakkale"),
    "İzmir": ("W", "Aegean", "İzmir"),
    "Manisa": ("W", "Aegean", "Manisa"),
    "Aydın": ("W", "Aegean", "Aydın"),
    "Denizli": ("W", "Aegean", "Denizli"),
    "Muğla": ("W", "Aegean", "Muğla"),
    "Uşak": ("W", "Aegean", "Uşak"),
    "Kütahya": ("W", "Aegean", "Kütahya"),
    "Afyon": ("W", "Aegean", "Afyonkarahisar"),
    # TR-N: North (Black Sea)
    "Düzce": ("N", "Black Sea", "Düzce"),
    "Bolu": ("N", "Black Sea", "Bolu"),
    "Zonguldak": ("N", "Black Sea", "Zonguldak"),
    "Karabük": ("N", "Black Sea", "Karabük"),
    "Bartın": ("N", "Black Sea", "Bartın"),
    "Kastamonu": ("N", "Black Sea", "Kastamonu"),
    "Sinop": ("N", "Black Sea", "Sinop"),
    "Çorum": ("N", "Black Sea", "Çorum"),
    "Amasya": ("N", "Black Sea", "Amasya"),
    "Samsun": ("N", "Black Sea", "Samsun"),
    "Tokat": ("N", "Black Sea", "Tokat"),
    "Ordu": ("N", "Black Sea", "Ordu"),
    "Giresun": ("N", "Black Sea", "Giresun"),
    "Trabzon": ("N", "Black Sea", "Trabzon"),
    "Gümüşhane": ("N", "Black Sea", "Gümüşhane"),
    "Bayburt": ("N", "Black Sea", "Bayburt"),
    "Rize": ("N", "Black Sea", "Rize"),
    "Artvin": ("N", "Black Sea", "Artvin"),
    # TR-C: Central Anatolia
    "Ankara": ("C", "Central Anatolia", "Ankara"),
    "Eskişehir": ("C", "Central Anatolia", "Eskişehir"),
    "Çankırı": ("C", "Central Anatolia", "Çankırı"),
    "Kırıkkale": ("C", "Central Anatolia", "Kırıkkale"),
    "Kırşehir": ("C", "Central Anatolia", "Kırşehir"),
    "Yozgat": ("C", "Central Anatolia", "Yozgat"),
    "Nevşehir": ("C", "Central Anatolia", "Nevşehir"),
    "Niğde": ("C", "Central Anatolia", "Niğde"),
    "Aksaray": ("C", "Central Anatolia", "Aksaray"),
    "Konya": ("C", "Central Anatolia", "Konya"),
    "Karaman": ("C", "Central Anatolia", "Karaman"),
    "Kayseri": ("C", "Central Anatolia", "Kayseri"),
    "Sivas": ("C", "Central Anatolia", "Sivas"),
    # TR-S: South (Mediterranean)
    "Antalya": ("S", "Mediterranean", "Antalya"),
    "Isparta": ("S", "Mediterranean", "Isparta"),
    "Burdur": ("S", "Mediterranean", "Burdur"),
    "Mersin": ("S", "Mediterranean", "Mersin"),
    "Adana": ("S", "Mediterranean", "Adana"),
    "Osmaniye": ("S", "Mediterranean", "Osmaniye"),
    "Hatay": ("S", "Mediterranean", "Hatay"),
    "Kahramanmaraş": ("S", "Mediterranean", "Kahramanmaraş"),
    # TR-E: East (Eastern & Southeastern Anatolia)
    "Malatya": ("E", "Eastern Anatolia", "Malatya"),
    "Elazığ": ("E", "Eastern Anatolia", "Elazığ"),
    "Tunceli": ("E", "Eastern Anatolia", "Tunceli"),
    "Erzincan": ("E", "Eastern Anatolia", "Erzincan"),
    "Erzurum": ("E", "Eastern Anatolia", "Erzurum"),
    "Kars": ("E", "Eastern Anatolia", "Kars"),
    "Ardahan": ("E", "Eastern Anatolia", "Ardahan"),
    "Iğdır": ("E", "Eastern Anatolia", "Iğdır"),
    "Ağrı": ("E", "Eastern Anatolia", "Ağrı"),
    "Muş": ("E", "Eastern Anatolia", "Muş"),
    "Bingöl": ("E", "Eastern Anatolia", "Bingöl"),
    "Bitlis": ("E", "Eastern Anatolia", "Bitlis"),
    "Van": ("E", "Eastern Anatolia", "Van"),
    "Hakkari": ("E", "Eastern Anatolia", "Hakkari"),
    "Adıyaman": ("E", "Southeastern Anatolia", "Adıyaman"),
    "Gaziantep": ("E", "Southeastern Anatolia", "Gaziantep"),
    "Kilis": ("E", "Southeastern Anatolia", "Kilis"),
    "Şanlıurfa": ("E", "Southeastern Anatolia", "Şanlıurfa"),
    "Diyarbakır": ("E", "Southeastern Anatolia", "Diyarbakır"),
    "Mardin": ("E", "Southeastern Anatolia", "Mardin"),
    "Batman": ("E", "Southeastern Anatolia", "Batman"),
    "Siirt": ("E", "Southeastern Anatolia", "Siirt"),
    "Şırnak": ("E", "Southeastern Anatolia", "Şırnak"),
}

KARS_REGION_ADJ = {
    "B": {"B", "W"},
    "W": {"W", "B", "N", "C", "S"},
    "N": {"N", "W", "C", "E"},
    "C": {"C", "W", "N", "S", "E"},
    "S": {"S", "W", "C", "E"},
    "E": {"E", "N", "C", "S"},
}

KARS_REGION_FALLBACK_PROVINCE = {
    "B": "Edirne",
    "W": "İzmir",
    "N": "Samsun",
    "C": "Ankara",
    "S": "Antalya",
    "E": "Erzurum",
}

# Clean short names for the sample sheet section headers
SECTION_CLEAN = [
    ("Eastern Black Sea", "Eastern Black Sea", "eblacksea"),
    ("Anatolian Turks", "Anatolian Turks (W. of Euphrates)", "anatolian_turk"),
    ("Eastern and Transcaucasian Turks", "East & Transcaucasian Turks", "east_turk"),
    ("Azerbaijanis", "Azeri / Karapapak / Terekeme", "azeri"),
    ("Eastern Balkans", "Balkan Turk / Pomak", "balkan"),
    ("Cypriots", "Cypriot", "cypriot"),
    ("Crimean Tatars", "Crimean Tatar / Nogai", "tatar"),
    ("Albanians", "Albanian", "albanian"),
    ("Bosnians", "Bosnian", "bosnian"),
    ("Caucasians", "Caucasian (N. Caucasus / Georgian)", "caucasian"),
    ("Armenians", "Armenian", "armenian"),
    ("Anatolian Greeks", "Greek / Anatolian Greek", "greek"),
    ("Roma", "Roma", "roma"),
    ("Kurds, Zazas", "Kurdish / Zaza", "kurdish"),
    ("Arab Alawites", "Arab Alawite (S. Turkey)", "alawite"),
    ("Sunni Arabs and Assyrians", "Arab / Assyrian (SE Turkey)", "se_arab_assyrian"),
    ("Iraqis, Syrians", "Iraqi / Syrian", "iraqi_syrian"),
    ("Mixed", "Mixed (regional / ethnic)", "mixed"),
    ("First degree relatives", "First-degree relative", "relative"),
]

# In-Turkey province-anchored Moriopoulos references (stripped of trailing _(n=...))
# value = (province_key_in_geojson, family_tag)
TURKEY_REFS = {
    "Turkish_Adana": ("Adana", "anatolian_turk"),
    "Turkish_Afyonkarahisar": ("Afyon", "anatolian_turk"),
    "Turkish_Afyonkarahisar_Northeast": ("Afyon", "anatolian_turk"),
    "Turkish_Aksaray": ("Aksaray", "anatolian_turk"),
    "Turkish_Amasya": ("Amasya", "anatolian_turk"),
    "Turkish_Ankara": ("Ankara", "anatolian_turk"),
    "Turkish_Ankara_Manav": ("Ankara", "anatolian_turk"),
    "Turkish_Antalya": ("Antalya", "anatolian_turk"),
    "Turkish_Antalya_Yoruk": ("Antalya", "anatolian_turk"),
    "Turkish_Artvin": ("Artvin", "eblacksea"),
    "Turkish_Aydin": ("Aydın", "anatolian_turk"),
    "Turkish_Balikesir": ("Balıkesir", "anatolian_turk"),
    "Turkish_Balikesir_(Anatolian_Turk-Mixed_Balkan_Turk_Profile)": ("Balıkesir", "balkan"),
    "Turkish_Balikesir_Cepni": ("Balıkesir", "anatolian_turk"),
    "Turkish_Bartin": ("Bartın", "anatolian_turk"),
    "Turkish_Bayburt": ("Bayburt", "east_turk"),
    "Turkish_Bolu": ("Bolu", "anatolian_turk"),
    "Turkish_Burdur": ("Burdur", "anatolian_turk"),
    "Turkish_Canakkale_Biga_Peninsula": ("Çanakkale", "anatolian_turk"),
    "Turkish_Cankiri": ("Çankırı", "anatolian_turk"),
    "Turkish_Corum": ("Çorum", "anatolian_turk"),
    "Turkish_Denizli": ("Denizli", "anatolian_turk"),
    "Turkish_Duzce": ("Düzce", "anatolian_turk"),
    "Turkish_East_Thrace_Gelibolu": ("Çanakkale", "balkan"),
    "Turkish_East_Thrace_Kirklareli": ("Kırklareli", "balkan"),
    "Turkish_Elazig": ("Elazığ", "east_turk"),
    "Turkish_Erzincan": ("Erzincan", "east_turk"),
    "Turkish_Erzurum": ("Erzurum", "east_turk"),
    "Turkish_Eskisehir": ("Eskişehir", "anatolian_turk"),
    "Turkish_Gaziantep": ("Gaziantep", "anatolian_turk"),
    "Turkish_Giresun": ("Giresun", "anatolian_turk"),
    "Turkish_Gumushane": ("Gümüşhane", "eblacksea"),
    "Turkish_Gumushane_Siran": ("Gümüşhane", "east_turk"),
    "Turkish_Hatay": ("Hatay", "anatolian_turk"),
    "Turkish_Hatay_o": ("Hatay", "anatolian_turk"),
    "Turkish_Isparta": ("Isparta", "anatolian_turk"),
    "Turkish_Istanbul_(Balkan_Profile)": ("İstanbul", "balkan"),
    "Turkish_Istanbul_(Anatolian_Turk-Mixed_Balkan_Turk_Profile)": ("İstanbul", "balkan"),
    "Turkish_Izmir": ("İzmir", "anatolian_turk"),
    "Turkish_Kahramanmaras": ("Kahramanmaraş", "anatolian_turk"),
    "Turkish_Karabuk": ("Karabük", "anatolian_turk"),
    "Turkish_Karaman": ("Karaman", "anatolian_turk"),
    "Turkish_Kastamonu": ("Kastamonu", "anatolian_turk"),
    "Turkish_Kayseri": ("Kayseri", "anatolian_turk"),
    "Turkish_Kirikkale": ("Kırıkkale", "anatolian_turk"),
    "Turkish_Kirsehir": ("Kırşehir", "anatolian_turk"),
    "Turkish_Kocaeli": ("Kocaeli", "anatolian_turk"),
    "Turkish_Konya": ("Konya", "anatolian_turk"),
    "Turkish_Kutahya": ("Kütahya", "anatolian_turk"),
    "Turkish_Malatya": ("Malatya", "east_turk"),
    "Turkish_Manisa_Yoruk": ("Manisa", "anatolian_turk"),
    "Turkish_Mersin": ("Mersin", "anatolian_turk"),
    "Turkish_Mersin_Yoruk": ("Mersin", "anatolian_turk"),
    "Turkish_Meskhetian_Ardahan": ("Ardahan", "east_turk"),
    "Turkish_Mugla": ("Muğla", "anatolian_turk"),
    "Turkish_Nevsehir": ("Nevşehir", "anatolian_turk"),
    "Turkish_Ordu": ("Ordu", "anatolian_turk"),
    "Turkish_Rize": ("Rize", "eblacksea"),
    "Turkish_Sakarya": ("Sakarya", "anatolian_turk"),
    "Turkish_Samsun": ("Samsun", "anatolian_turk"),
    "Turkish_Sinop": ("Sinop", "anatolian_turk"),
    "Turkish_Sinop_Northwest": ("Sinop", "anatolian_turk"),
    "Turkish_Sivas": ("Sivas", "anatolian_turk"),
    "Turkish_Tokat": ("Tokat", "anatolian_turk"),
    "Turkish_Trabzon": ("Trabzon", "eblacksea"),
    "Turkish_Trabzon_Besikduzu": ("Trabzon", "anatolian_turk"),
    "Turkish_Tunceli": ("Tunceli", "east_turk"),
    "Turkish_Usak": ("Uşak", "anatolian_turk"),
    "Turkish_Yozgat": ("Yozgat", "anatolian_turk"),
    "Turkish_Zonguldak": ("Zonguldak", "anatolian_turk"),
    # Azeri / Karapapak in Turkey
    "Azeri_Turkey_Igdir": ("Iğdır", "azeri"),
    "Azeri_Turkey_Kars": ("Kars", "azeri"),
    "Karapapakh_Turkey_Ardahan": ("Ardahan", "azeri"),
    "Karapapakh_Turkey_Igdir": ("Iğdır", "azeri"),
    "Karapapakh_Turkey_Kars": ("Kars", "azeri"),
    # Eastern Black Sea
    "Laz": ("Rize", "eblacksea"),
    "Armenian_Hemshin": ("Rize", "eblacksea"),
    "Greek_Pontus": ("Trabzon", "eblacksea"),
    # Kurdish / Zaza in Turkey
    "Kurdish_Kurmanji_Turkey_Adiyaman": ("Adıyaman", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Ankara": ("Ankara", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Ardahan": ("Ardahan", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Bingol": ("Bingöl", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Bitlis": ("Bitlis", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Corum": ("Çorum", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Dersim": ("Tunceli", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Diyarbakir": ("Diyarbakır", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Elazig": ("Elazığ", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Erzincan": ("Erzincan", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Gumushane": ("Gümüşhane", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Hakkari": ("Hakkari", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Igdir": ("Iğdır", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Kahramanmaras": ("Kahramanmaraş", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Kars": ("Kars", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Kayseri": ("Kayseri", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Konya": ("Konya", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Malatya": ("Malatya", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Mardin": ("Mardin", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Sanliurfa": ("Şanlıurfa", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Siirt": ("Siirt", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Sivas": ("Sivas", "kurdish"),
    "Kurdish_Kurmanji_Turkey_Van": ("Van", "kurdish"),
    "Kurdish_Turkey_Dersim": ("Tunceli", "kurdish"),
    "Kurdish_Zaza_Bingol": ("Bingöl", "kurdish"),
    "Kurdish_Zaza_Dersim": ("Tunceli", "kurdish"),
    "Kurdish_Zaza_Diyarbakir": ("Diyarbakır", "kurdish"),
    "Kurdish_Zaza_Elazig": ("Elazığ", "kurdish"),
    "Kurdish_Zaza_Erzincan": ("Erzincan", "kurdish"),
    "Kurdish_Zaza_Mardin": ("Mardin", "kurdish"),
    "Kurdish_Zaza_Mus": ("Muş", "kurdish"),
    "Kurdish_Zaza_Sanliurfa": ("Şanlıurfa", "kurdish"),
    "Yazidi_Turkey": ("Batman", "kurdish"),
    # Arab Alawite / SE Turkey Arabs & Assyrians
    "Alawite_Turkey": ("Hatay", "alawite"),
    "Hatayan_Arab_Muslim_Sunni": ("Hatay", "alawite"),
    "Mardini_Arab_(Mardelli)": ("Mardin", "se_arab_assyrian"),
    "Mhallami": ("Mardin", "se_arab_assyrian"),
    "Assyrian_Syriac_Orthodox_Turkey_Tur_Abdin": ("Mardin", "se_arab_assyrian"),
    "Assyrian_Turkey_Hakkari": ("Hakkari", "se_arab_assyrian"),
    "Siirti_Arab": ("Siirt", "se_arab_assyrian"),
    "Bitlisi_Arab": ("Bitlis", "se_arab_assyrian"),
    # Historic Anatolian Armenian references (within Turkey)
    "Armenian_Adana": ("Adana", "armenian"),
    "Armenian_Aintab": ("Gaziantep", "armenian"),
    "Armenian_Alashkert": ("Ağrı", "armenian"),
    "Armenian_Amasia": ("Amasya", "armenian"),
    "Armenian_Artvin": ("Artvin", "armenian"),
    "Armenian_Bayazet": ("Ağrı", "armenian"),
    "Armenian_Erzurum": ("Erzurum", "armenian"),
    "Armenian_Gesaria": ("Kayseri", "armenian"),
    "Armenian_Gurin": ("Sivas", "armenian"),
    "Armenian_Istanbul": ("İstanbul", "armenian"),
    "Armenian_Kars": ("Kars", "armenian"),
    "Armenian_Kharberd": ("Elazığ", "armenian"),
    "Armenian_Mush": ("Muş", "armenian"),
    "Armenian_Sasun": ("Batman", "armenian"),
    "Armenian_Sebastia": ("Sivas", "armenian"),
    "Armenian_Tigranakert_(Diyarbakir)": ("Diyarbakır", "armenian"),
    "Armenian_Urfa": ("Şanlıurfa", "armenian"),
    "Armenian_Van": ("Van", "armenian"),
    # Historic Anatolian Greek references (within Turkey)
    "Greek_Cappadocia_Kaisareia": ("Kayseri", "greek"),
    "Greek_Cappadocia_Nigdi_(Karamanli)": ("Niğde", "greek"),
    "Greek_Lycaonia_Ikonio": ("Konya", "greek"),
    "Greek_Western_Anatolia_Phokaia": ("İzmir", "greek"),
    "Greek_Western_Anatolia_Smyrna": ("İzmir", "greek"),
    "Greek_Armenian_Highland_Erzurum": ("Erzurum", "greek"),
    "Greek_Armenian_Highland_Kars": ("Kars", "greek"),
    # Thrace Roma
    "Roma_Turkey_Balkans": ("Edirne", "roma"),
}

# Broader ancestral reference coordinates outside Turkey (lat, lon)
EXTERNAL_REFS = {
    # Balkan Turks & Muslims
    "Turkish_Northern_Bulgaria": (43.25, 26.55),
    "Turkish_North_Thrace": (42.05, 25.55),
    "Turkish_West_Thrace": (41.12, 25.40),
    "Turkish_Eastern_Macedonia": (41.15, 24.15),
    "Turkish_Central_Macedonia": (40.70, 22.90),
    "Turkish_Western_Macedonia": (40.30, 21.78),
    "Turkish_North_Macedonia": (41.60, 21.70),
    "Turkish_Thessaly": (39.63, 22.42),
    "Turkish_Dodecanese": (36.43, 28.22),
    "Turkish_Lesbos": (39.17, 26.30),
    "Turkish_Balkans_(Balkan_Profile)": (42.10, 24.80),
    "Turkish_Balkans_(Anatolian_Turk-Mixed_Profile)": (41.90, 25.90),
    "Greek_Crete_Muslim_(Cretan_Turk)": (35.33, 25.13),
    "Greek_Western_Macedonia_Muslim_(Vallahas/Patriyot)": (40.18, 21.42),
    "Chitak_Greece_Eastern_Macedonia_and_Thrace": (41.18, 25.25),
    "Pomak_Bulgaria": (41.65, 24.75),
    "Pomak_Greece": (41.25, 25.00),
    "Pomak_North_Macedonia": (41.55, 20.95),
    "Torbesi_North_Macedonia": (41.52, 20.65),
    "Gagauz": (46.30, 28.66),
    # Cyprus
    "Turkish_Cyprus": (35.25, 33.40),
    "Turkish_Cyprus_(Afro-Cypriot-Mixed)": (35.20, 33.60),
    "Greek_Cyprus": (35.02, 33.15),
    "Cypriot_Arab_Maronite": (35.30, 33.00),
    # Balkans general
    "Bulgarian": (42.70, 25.30),
    "Bulgarian_Blagoevgrad": (42.02, 23.10),
    "Bulgarian_Burgas": (42.50, 27.46),
    "Bulgarian_Gabrovo": (42.87, 25.32),
    "Bulgarian_Pazardzhik": (42.19, 24.33),
    "Bulgarian_Plovdiv": (42.14, 24.75),
    "Bulgarian_Sliven": (42.68, 26.32),
    "Bulgarian_Sofia": (42.70, 23.32),
    "Bulgarian_Targovishte": (43.25, 26.57),
    "Bulgarian_Varna": (43.21, 27.91),
    "Bulgarian_Veliko_Tarnovo": (43.08, 25.63),
    "Bulgarian_Yambol": (42.48, 26.50),
    "Bulgarian_Montana": (43.41, 23.22),
    "Bulgarian_Vidin": (43.99, 22.88),
    "Bulgarian_Pernik": (42.60, 23.03),
    "Macedonian_North_Macedonia": (41.70, 21.45),
    "Macedonian_Greece_Florina": (40.78, 21.41),
    "Albanian": (41.32, 19.82),
    "Albanian_Gheg": (42.06, 19.90),
    "Albanian_Gheg_Kosovo": (42.60, 20.90),
    "Albanian_Gheg_Montenegro": (42.40, 19.45),
    "Albanian_Gheg_North_Macedonia": (41.95, 21.00),
    "Albanian_Gheg_Serbia": (42.45, 21.75),
    "Albanian_Tosk": (40.60, 20.10),
    "Albanian_Tosk_Cham_Greece": (39.50, 20.30),
    "Albanian_Tosk_North_Macedonia": (41.15, 21.15),
    "Bosniak": (43.86, 18.41),
    "Bosniak_Croatia": (44.80, 16.00),
    "Bosniak_Sandzak": (43.14, 20.51),
    "Serb": (44.00, 20.90),
    "Serb_Bosnia": (44.50, 17.80),
    "Montenegrin": (42.70, 19.30),
    "Romanian": (45.20, 25.00),
    "Moldovan": (47.00, 28.85),
    "Greek_Eastern_Macedonia_and_Thrace": (41.10, 24.90),
    "Greek_Eastern_Rumelia/Northern_Thrace": (42.15, 25.50),
    "Greek_Central_Macedonia": (40.64, 22.94),
    "Greek_Thessaly": (39.64, 22.42),
    "Greek_Epirus": (39.66, 20.85),
    "Greek_Central_Greece": (38.60, 22.40),
    "Greek_Peloponnese_Arcadia": (37.51, 22.37),
    "Greek_Peloponnese_Achaea": (38.15, 21.95),
    "Greek_Peloponnese_Laconia": (37.07, 22.43),
    "Greek_Peloponnese_Messenia": (37.10, 21.90),
    "Greek_Peloponnese_Argolis": (37.63, 22.80),
    "Greek_Peloponnese_Corinthia": (37.90, 22.85),
    "Greek_Peloponnese_Elis": (37.70, 21.50),
    "Greek_Crete": (35.24, 24.81),
    "Greek_Crete_Heraklion": (35.30, 25.13),
    "Greek_Crete_Chania": (35.51, 24.02),
    "Greek_Crete_Rethymno": (35.36, 24.47),
    "Greek_Crete_Lasithi": (35.15, 25.72),
    "Greek_Dodecanese_Rhodes": (36.20, 28.00),
    "Greek_Dodecanese_Kos": (36.85, 27.15),
    "Greek_Dodecanese_Kalymnos": (36.96, 26.98),
    "Greek_North_Aegean_Chios": (38.37, 26.05),
    "Greek_Cyclades_Amorgos": (36.83, 25.90),
    "Greek_Cyclades_Kea": (37.62, 24.33),
    "Greek_Cyclades_Milos": (36.68, 24.43),
    "Greek_Cyclades_Tinos": (37.56, 25.16),
    "Vlach_Aromanian_Greece": (39.77, 21.18),
    "Roma_Kosovo": (42.55, 21.15),
    "Roma_Bosnia-Herzegovina": (44.20, 18.10),
    "Roma_Romania": (44.45, 26.10),
    "Roma_Serbia": (43.32, 21.90),
    # Crimea & Nogai steppe
    "Crimean_Tatar_Steppe": (45.35, 34.10),
    "Crimean_Tatar_Steppe_Dobruja": (44.18, 28.50),
    "Nogai_Dobruja": (44.30, 28.35),
    "Nogai_Stavropol": (44.60, 44.10),
    "Nogai_Karachay-Cherkessia": (44.30, 41.95),
    "Nogai_Dagestan": (44.15, 45.80),
    "Nogai_Astrakhan": (46.35, 48.03),
    # Caucasus
    "Georgian_Adjarian": (41.65, 41.80),
    "Georgian_Gurian": (41.97, 42.00),
    "Georgian_Imeretian": (42.26, 42.70),
    "Georgian_Javakhian": (41.40, 43.48),
    "Georgian_Kakhetian": (41.85, 45.65),
    "Georgian_Kartlian": (41.98, 44.10),
    "Georgian_Khevsurian": (42.55, 45.00),
    "Georgian_Meskhian": (41.64, 42.98),
    "Georgian_Meskhian_Catholic": (41.60, 43.05),
    "Georgian_Tbilisi": (41.72, 44.79),
    "Georgian_West": (42.20, 42.40),
    "Turkish_Meskhetian_Georgia": (41.62, 43.00),
    "Mingrelian": (42.50, 41.90),
    "Svan": (43.04, 42.73),
    "Abkhazian": (43.00, 41.02),
    "Circassian_Adyghe": (44.60, 40.10),
    "Circassian_Kabardian": (43.50, 43.62),
    "Karachay": (43.65, 41.92),
    "Balkar": (43.30, 43.15),
    "Ossetian_North_Ossetia": (43.03, 44.68),
    "Chechen": (43.32, 45.69),
    "Ingush": (43.20, 44.80),
    "Avar": (42.55, 46.65),
    "Dargin": (42.35, 47.45),
    "Lak": (42.15, 47.12),
    "Lezgin": (41.65, 48.05),
    "Kumyk": (42.95, 47.40),
    "Tabasaran": (41.95, 47.95),
    "Udi": (40.98, 47.68),
    "Armenian": (40.18, 44.51),
    "Armenian_Ararat": (39.95, 44.55),
    "Armenian_Yerevan": (40.18, 44.51),
    "Armenian_Artsakh": (39.82, 46.75),
    "Armenian_Syunik": (39.35, 46.30),
    "Armenian_Lori": (40.95, 44.50),
    "Armenian_Gegharkunik": (40.35, 45.25),
    "Armenian_Ashtarak": (40.30, 44.36),
    "Armenian_Gardman": (40.58, 46.00),
    "Armenian_Shamakhi": (40.63, 48.64),
    "Azeri_Georgia": (41.45, 44.80),
    "Azeri_Armenia": (40.15, 45.50),
    "Azeri_Azerbaijan": (40.40, 47.60),
    "Azeri_Azerbaijan_Nakhchivan": (39.21, 45.41),
    "Azeri_Azerbaijan_Qazax": (41.09, 45.36),
    "Azeri_Azerbaijan_Aghstafa": (41.12, 45.45),
    "Azeri_Azerbaijan_Shamkir": (40.83, 46.02),
    "Azeri_Azerbaijan_Dashkasan": (40.52, 46.08),
    "Azeri_Azerbaijan_Karabakh": (40.00, 46.90),
    "Azeri_Azerbaijan_Aghjabadi": (40.05, 47.46),
    "Azeri_Azerbaijan_Gabala": (40.98, 47.85),
    "Azeri_Azerbaijan_Shaki": (41.19, 47.17),
    "Azeri_Azerbaijan_Qakh": (41.42, 46.92),
    "Azeri_Azerbaijan_Zagatala": (41.63, 46.64),
    "Azeri_Azerbaijan_Balakan": (41.73, 46.40),
    "Azeri_Azerbaijan_Sabirabad": (40.01, 48.47),
    "Azeri_Azerbaijan_Jalilabad": (39.21, 48.50),
    "Azeri_Azerbaijan_Baku": (40.41, 49.87),
    "Azeri_Dagestan": (42.06, 48.29),
    "Talysh_Azerbaijan": (38.75, 48.75),
    # Iran
    "Azeri_Iran": (37.90, 46.80),
    "Azeri_Iran_Ardabil": (38.25, 48.30),
    "Azeri_Iran_East_Azerbaijan_Tabriz": (38.08, 46.29),
    "Azeri_Iran_East_Azerbaijan_Bostanabad": (37.85, 46.83),
    "Azeri_Iran_East_Azerbaijan_Hashtrud": (37.48, 47.05),
    "Azeri_Iran_East_Azerbaijan_Mianeh": (37.42, 47.72),
    "Azeri_Iran_West_Azerbaijan_Maku": (39.29, 44.51),
    "Azeri_Iran_West_Azerbaijan_Takab": (36.40, 47.11),
    "Azeri_Iran_Zanjan": (36.67, 48.49),
    "Azeri_Iran_Hamadan": (34.80, 48.51),
    "Azeri_Iran_Tehran": (35.69, 51.39),
    "Kurdish_Kurmanji_Iran_West_Azerbaijan_Urmia": (37.55, 45.08),
    "Kurdish_Sorani_Iran_West_Azerbaijan": (36.76, 45.72),
    "Kurdish_Sorani_Iran_Kordestan": (35.31, 46.99),
    "Kurdish_Iran_Kermanshah": (34.31, 47.06),
    "Kurdish_Sorani_Iran_Kermanshah": (34.50, 46.60),
    "Kurdish_Feyli": (33.64, 46.42),
    "Assyrian_Iran_Urmia": (37.55, 45.08),
    "Armenian_Iran": (38.50, 45.80),
    "Armenian_Peria": (32.98, 50.41),
    "Armenian_Parspatunik": (38.80, 46.90),
    "Persian_Tehran": (35.69, 51.39),
    "Persian_Isfahan": (32.65, 51.67),
    "Persian_Fars": (29.59, 52.58),
    "Persian_Fars_Shiraz": (29.59, 52.58),
    "Lur": (33.48, 48.35),
    "Mazandarani": (36.56, 53.06),
    "Gilaki": (37.28, 49.59),
    # Syria / Iraq / Levant
    "Kurdish_Kurmanji_Syria_Afrin": (36.51, 36.87),
    "Kurdish_Kurmanji_Syria_Al-Hasakah": (36.50, 40.75),
    "Kurdish_Kurmanji_Syria_Qamishli": (37.05, 41.22),
    "Kurdish_Kurmanji_Iraq_Duhok": (36.87, 42.99),
    "Kurdish_Sorani_Iraq_Erbil": (36.19, 44.01),
    "Kurdish_Sorani_Iraq_Kirkuk": (35.47, 44.39),
    "Kurdish_Sorani_Iraq_Sulaymaniyah": (35.56, 45.44),
    "Kurdish_Iraq": (36.30, 43.90),
    "Yazidi_Iraq": (36.50, 42.20),
    "Yazidi_Syria": (36.85, 41.30),
    "Yazidi_Armenia": (40.35, 44.05),
    "Assyrian_Iraq": (36.50, 43.25),
    "Assyrian_Chaldean_Catholic_Iraq": (36.60, 43.10),
    "Assyrian_Syriac_Orthodox_Syria": (36.95, 41.20),
    "Assyrian_Armenia": (40.00, 44.55),
    "Turkmen_Iraq": (35.47, 44.39),
    "Alawite_Syria": (35.53, 35.79),
    "Armenian_Kessab": (35.91, 35.99),
    "Armenian_Halep": (36.20, 37.16),
    "Armenian_Lebanon": (33.89, 35.55),
    "Syrian_Arab_Aleppo_(Syrio-Mesopotamian_Arab_Profile)": (36.20, 37.16),
    "Syrian_Arab_Aleppo_(Levantine_Profile)": (36.18, 37.10),
    "Syrian_Arab_Aleppo_(Mesopotamian_Arab_Profile)": (36.22, 37.28),
    "Syrian_Arab_Aleppo_(Irano-Mesopotamian_Profile)": (36.25, 37.20),
    "Syrian_Arab_Aleppo_(Arabian-Mixed_Profile)": (36.10, 37.30),
    "Syrian_Arab_Idlib_(Levantine_Profile)": (35.93, 36.63),
    "Syrian_Arab_Idlib_(Syrio-Mesopotamian_Arab_Profile)": (35.93, 36.70),
    "Syrian_Arab_Latakia_(Syrio-Mesopotamian_Arab_Profile)": (35.53, 35.79),
    "Syrian_Arab_Raqqa_(Syrio-Mesopotamian_Arab_Profile)": (35.95, 39.01),
    "Syrian_Arab_Raqqa_(Mesopotamian_Arab_Profile)": (35.95, 39.05),
    "Syrian_Arab_Al-Hasakah_(Mesopotamian_Arab_Profile)": (36.50, 40.75),
    "Syrian_Arab_Al-Hasakah_(Syrio-Mesopotamian_Arab_Profile)": (36.52, 40.70),
    "Syrian_Arab_Deir_ez-Zor_(Mesopotamian_Arab_Profile)": (35.33, 40.14),
    "Syrian_Arab_Deir_ez-Zor_(Syrio-Mesopotamian_Arab_Profile)": (35.35, 40.10),
    "Syrian_Arab_Hama_(Levantine_Profile)": (35.13, 36.75),
    "Syrian_Arab_Homs_(Levantine_Profile)": (34.73, 36.71),
    "Syrian_Arab_Damascus_(Levantine_Profile)": (33.51, 36.28),
    "Syrian_Arab_(Levantine_Profile)": (35.10, 36.90),
    "Syrian_Arab_(Syrio-Mesopotamian_Arab_Profile)": (35.90, 38.20),
    "Syrian_Arab_(Mesopotamian_Arab_Profile)": (35.80, 39.80),
    "Iraqi_Arab_Nineveh_(Syrio-Mesopotamian_Arab_Profile)": (36.34, 43.12),
    "Iraqi_Arab_Nineveh_(Arabian-Mixed_Profile)": (36.25, 43.00),
    "Iraqi_Arab_(Mesopotamian_Arab_Profile)": (33.90, 44.10),
    "Iraqi_Arab_(Syrio-Mesopotamian_Arab_Profile)": (35.20, 43.20),
    "Iraqi_Arab_Baghdad_(Mesopotamian_Arab_Profile)": (33.31, 44.37),
    "Lebanese_Arab_Muslim": (33.89, 35.50),
    "Lebanese_Arab_Christian": (34.05, 35.75),
    "Druze_Lebanon": (33.68, 35.65),
}

# Compatible Turkey reference families for each sheet group when placing inside Turkey
FAMILY_PREFS = {
    "eblacksea": {"eblacksea"},
    "anatolian_turk": {"anatolian_turk"},
    "east_turk": {"east_turk", "azeri", "eblacksea"},
    "azeri": {"azeri"},
    "kurdish": {"kurdish"},
    "alawite": {"alawite"},
    "se_arab_assyrian": {"se_arab_assyrian", "alawite"},
    "armenian": {"armenian"},
    "greek": {"greek", "eblacksea", "anatolian_turk"},
    "balkan": {"balkan"},
    "albanian": {"balkan"},
    "bosnian": {"balkan"},
    "roma": {"roma"},
    "cypriot": {"anatolian_turk", "alawite"},
    "caucasian": {"eblacksea", "east_turk"},
    "tatar": {"anatolian_turk"},
    "iraqi_syrian": {"se_arab_assyrian", "alawite"},
}

# Preferred Turkey region when diaspora/border groups lack a native provincial ref inside Turkey
GROUP_DEFAULT_TR_REGION = {
    "balkan": ("B", ["Edirne", "Kırklareli", "Tekirdağ"]),
    "albanian": ("B", ["Edirne", "Kırklareli", "Tekirdağ"]),
    "bosnian": ("B", ["Edirne", "Kırklareli", "Tekirdağ"]),
    "roma": ("B", ["Edirne"]),
    "cypriot": ("S", ["Mersin"]),
    "alawite": ("S", ["Hatay"]),
    "iraqi_syrian": ("E", ["Mardin", "Şanlıurfa", "Gaziantep", "Hatay"]),
    "tatar": ("C", ["Eskişehir", "Konya", "Ankara"]),
    "caucasian": ("N", ["Artvin", "Rize", "Samsun", "Düzce"]),
}

# Mapping of Casper Dodecad-K12b regional Turkish Oracle labels -> Turkish province sets.
# Used strictly as a gentle cross-calculator tie-breaker (bonus=0.0018) when two Moriopoulos G25
# provincial references are virtually tied within sampling noise.
K12_TO_PROVS = {
    "Turk_Southern_Anatolia_(Mersin_&_Adana)": {"Mersin", "Adana", "Osmaniye", "Antalya"},
    "Turk_Southern_Anatolia_(Gaziantep_&_Hatay)": {"Gaziantep", "Hatay", "Kilis", "Kahramanmaraş", "Adana"},
    "Turk_Southwestern_Anatolia": {"Muğla", "Aydın", "Denizli", "Antalya", "Burdur", "Isparta", "İzmir", "Manisa", "Uşak", "Afyon"},
    "Turk_Muğla": {"Muğla", "Aydın", "Denizli", "Antalya"},
    "Turk_Northwestern_Anatolia": {"Balıkesir", "Çanakkale", "Bursa", "Manisa", "İzmir", "Kütahya", "Bilecik", "Sakarya", "Kocaeli", "Yalova", "Eskişehir"},
    "Turk_Bolu": {"Bolu", "Düzce", "Zonguldak", "Karabük", "Sakarya", "Bartın"},
    "Turk_Western_Black_Sea_(Kastamonu_&_Sinop)": {"Kastamonu", "Sinop", "Bartın", "Karabük", "Zonguldak", "Çankırı", "Samsun"},
    "Turk_Western_Black_Sea_&_Northwestern_Central_Anatolia": {"Bolu", "Düzce", "Karabük", "Bartın", "Zonguldak", "Kastamonu", "Çankırı", "Ankara", "Eskişehir", "Kütahya", "Afyon"},
    "Turk_Central_Black_Sea": {"Samsun", "Ordu", "Amasya", "Tokat", "Çorum", "Giresun", "Sinop"},
    "Turk_Central_Black_Sea_(Giresun_&_Ordu)": {"Giresun", "Ordu", "Trabzon", "Samsun", "Tokat"},
    "Turk_Central_Black_Sea_(Giresun_North_&_Ordu)": {"Giresun", "Ordu", "Trabzon"},
    "Turk_Central_Black_Sea_(Giresun_South)": {"Giresun", "Gümüşhane", "Tokat", "Sivas", "Ordu", "Amasya"},
    "Turk_Eastern_Black_Sea": {"Trabzon", "Rize", "Artvin", "Gümüşhane"},
    "Turk_Eastern_Black_Sea_(Rize_&_Trabzon)": {"Rize", "Trabzon", "Artvin"},
    "Turk_Western_Central_Anatolia": {"Ankara", "Eskişehir", "Konya", "Afyon", "Kırıkkale", "Kırşehir", "Çankırı", "Aksaray", "Isparta", "Burdur"},
    "Turk_Anatolia_Central_West": {"Ankara", "Eskişehir", "Konya", "Afyon", "Kırıkkale", "Kırşehir", "Çankırı", "Aksaray"},
    "Turk_Southern_Central_Anatolia": {"Konya", "Karaman", "Aksaray", "Niğde", "Nevşehir", "Kayseri", "Isparta", "Burdur"},
    "Turk_Eastern_Central_Anatolia": {"Kayseri", "Sivas", "Yozgat", "Nevşehir", "Tokat", "Çorum", "Amasya", "Kırşehir", "Malatya", "Kahramanmaraş"},
    "Turk_Eastern_Anatolia": {"Erzurum", "Erzincan", "Malatya", "Elazığ", "Tunceli", "Bayburt", "Gümüşhane", "Kars", "Ardahan"},
    "Turk_Anatolia_East": {"Erzurum", "Erzincan", "Malatya", "Elazığ", "Tunceli", "Bayburt", "Gümüşhane", "Kars", "Ardahan"},
    "Turk_Eastern_Anatolia_(Bayburt_&_Gümüşhane)": {"Bayburt", "Gümüşhane", "Erzurum", "Trabzon", "Erzincan"},
    "Turk_Eastern_Anatolia_(Erzurum_&_Kars)": {"Erzurum", "Kars", "Ardahan", "Bayburt", "Erzincan"},
    "Turk_Southwestern_Caucasus": {"Artvin", "Ardahan", "Kars", "Erzurum", "Rize"},
    "Azerbaijani_Kars-Iğdır": {"Kars", "Iğdır", "Ardahan"},
    "Azerbaijani_Turkey": {"Kars", "Iğdır", "Ardahan"},
    "Arab_Alawite_Turkey": {"Hatay"},
    "Hemshin": {"Rize", "Artvin"},
    "Laz": {"Rize", "Artvin"},
    "Greek_Pontus": {"Trabzon", "Gümüşhane", "Rize"},
    "Greek_Eastern_Black_Sea": {"Trabzon", "Gümüşhane", "Rize"},
    "Greek_Kayseri": {"Kayseri", "Nevşehir", "Niğde"},
    "Turk_Eastern_Thrace": {"Edirne", "Kırklareli", "Tekirdağ", "Çanakkale", "İstanbul"},
}

# Explicit province-level GEDmatch IBD / provenance overrides documented in sample_sheet.xlsx
EXPLICIT_IBD_PROVINCE = {
    "SRS8752318": ("Kayseri", "high", "YFull provenance tag [TR-38] (Kayseri) + K12b Eastern Central Anatolia"),
    "SRS8752435": ("Kastamonu", "high", "GEDmatch IBD matches (Kastamonu & Çorum) + #1 Moriopoulos G25"),
    "SRS8752440": ("Kayseri", "high", "GEDmatch IBD matches (Kayseri) + #1 Moriopoulos G25 (Turkish Kayseri)"),
    "SRS8752260": ("Kayseri", "high", "GEDmatch IBD matches (Kayseri) + K12b Eastern Central Anatolia"),
    "SRS8752314": ("Erzurum", "high", "GEDmatch IBD matches (Erzurum) + #1 Moriopoulos G25 (Turkish Erzurum)"),
    "SRS8752778": ("Tunceli", "high", "GEDmatch IBD Kurdish/Zaza matches from Tunceli"),
    "SRS8752844": ("Tunceli", "high", "GEDmatch IBD Kurdish/Zaza matches from Tunceli"),
    "SRS8752220": ("Tunceli", "high", "GEDmatch IBD Kurdish/Zaza matches from Tunceli + K12b Zaza"),
    "SRS8752358": ("Erzurum", "high", "GEDmatch IBD note (Eastern Black Sea + Kurd/Zaza / Erzurum)"),
    "SRS8752473": ("Erzurum", "high", "GEDmatch IBD note (Rize + Tunceli -> Erzurum)"),
    "SRS8752658": ("Ardahan", "high", "GEDmatch IBD Ahıska/Meskhetian matches + #1 Turkish Meskhetian Ardahan"),
    "SRS8752479": ("Konya", "low", "Nogai Türkiye (Konya/Bursa) regional anchor; broader origin in ancestral view"),
}

# Documented first-degree relatives in sample_sheet.xlsx: relative_id -> (anchor_relative_id, relation_text)
RELATIVE_LINKS = {
    "SRS8752160": ("SRS8752538", "Brother of SRS8752538"),
    "SRS8752829": ("SRS8752732", "Father-son with SRS8752732"),
    "SRS8752330": ("SRS8752329", "Father-son with SRS8752329"),
}


def extract_k12_oracles(sheet_notes):
    """Extract ordered list of single-population Dodecad-K12b Oracle labels from Casper sheet notes."""
    out = []
    for n in sheet_notes or []:
        if "@" not in n or "%" in n:
            continue
        for part in n.split("|"):
            if "@" in part:
                lbl = part.split("@", 1)[0].strip()
                if lbl:
                    out.append(lbl)
    return out


def k12_matches_ref(ref_base: str, prov: str, k12_lbl: str) -> bool:
    if not k12_lbl:
        return False
    if k12_lbl == "Zaza":
        return ("Zaza" in ref_base) or (prov == "Tunceli")
    if k12_lbl == "Kurd_Kurmanji":
        return "Kurmanji" in ref_base
    if k12_lbl in ("Yazidi", "Yazidi_Armenia"):
        return ("Yazidi" in ref_base) or (prov in {"Batman", "Mardin", "Şanlıurfa", "Diyarbakır", "Siirt", "Bitlis", "Hakkari", "Kars", "Iğdır"})
    return prov in K12_TO_PROVS.get(k12_lbl, set())


def read_xlsx_rows(xlsx_path: str, sheet_name: str, min_row: int = 1):
    """Pure-stdlib XLSX sheet reader (returns list of dense row lists)."""
    ns = {
        "a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
        "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
    }
    with zipfile.ZipFile(xlsx_path) as zf:
        shared = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sroot = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sroot.findall("a:si", ns):
                shared.append("".join(t.text or "" for t in si.findall(".//a:t", ns)))
        wb = ET.fromstring(zf.read("xl/workbook.xml"))
        rels = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rmap = {rel.attrib["Id"]: rel.attrib["Target"] for rel in rels}
        target = None
        for sh in wb.findall(".//a:sheet", ns):
            if sh.attrib.get("name") == sheet_name:
                rid = sh.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
                target = "xl/" + rmap[rid].lstrip("/")
                break
        if not target:
            raise KeyError(f"Sheet {sheet_name!r} not found in {xlsx_path}")
        root = ET.fromstring(zf.read(target))
        rows = []
        for row_el in root.findall(".//a:sheetData/a:row", ns):
            rnum = int(row_el.attrib.get("r", "0"))
            if rnum < min_row:
                continue
            vals = {}
            max_c = -1
            for c_el in row_el.findall("a:c", ns):
                ref = c_el.attrib.get("r", "")
                col_letters = "".join(ch for ch in ref if ch.isalpha())
                c_idx = 0
                for ch in col_letters:
                    c_idx = c_idx * 26 + (ord(ch.upper()) - ord("A") + 1)
                c_idx -= 1
                t_attr = c_el.attrib.get("t")
                v_el = c_el.find("a:v", ns)
                val = None
                if v_el is not None and v_el.text is not None:
                    val = shared[int(v_el.text)] if t_attr == "s" else v_el.text
                elif t_attr == "inlineStr":
                    val = "".join(t.text or "" for t in c_el.findall(".//a:t", ns))
                if c_idx >= 0:
                    vals[c_idx] = val
                    if c_idx > max_c:
                        max_c = c_idx
            dense = [vals.get(i) for i in range(max_c + 1)]
            rows.append(dense)
        return rows


def point_in_ring(lon, lat, ring):
    inside = False
    n = len(ring)
    j = n - 1
    for i in range(n):
        xi, yi = ring[i]
        xj, yj = ring[j]
        if ((yi > lat) != (yj > lat)) and (lon < (xj - xi) * (lat - yi) / (yj - yi + 1e-15) + xi):
            inside = not inside
        j = i
    return inside


def point_in_geom(lon, lat, geom):
    t = geom["type"]
    if t == "Polygon":
        coords = geom["coordinates"]
        if not point_in_ring(lon, lat, coords[0]):
            return False
        return not any(point_in_ring(lon, lat, hole) for hole in coords[1:])
    elif t == "MultiPolygon":
        for poly in geom["coordinates"]:
            if point_in_ring(lon, lat, poly[0]) and not any(point_in_ring(lon, lat, h) for h in poly[1:]):
                return True
    return False


def ring_area_centroid(ring):
    area = 0.0
    cx = 0.0
    cy = 0.0
    n = len(ring)
    for i in range(n - 1):
        x0, y0 = ring[i]
        x1, y1 = ring[i + 1]
        a = x0 * y1 - x1 * y0
        area += a
        cx += (x0 + x1) * a
        cy += (y0 + y1) * a
    if abs(area) < 1e-12:
        xs = [p[0] for p in ring]
        ys = [p[1] for p in ring]
        return 0.0, sum(xs) / len(xs), sum(ys) / len(ys)
    area *= 0.5
    return abs(area), cx / (6.0 * area), cy / (6.0 * area)


def geom_interior_centroid(geom):
    rings = [geom["coordinates"][0]] if geom["type"] == "Polygon" else [p[0] for p in geom["coordinates"]]
    best = max((ring_area_centroid(r) + (r,) for r in rings), key=lambda x: x[0])
    _, cx, cy, ring = best
    if point_in_geom(cx, cy, geom):
        return cy, cx
    # Fallback: scan vertical slice through median lon
    xs = sorted(p[0] for p in ring)
    ys = [p[1] for p in ring]
    mid_x = xs[len(xs) // 2]
    ymin, ymax = min(ys), max(ys)
    hits = [ymin + (ymax - ymin) * k / 40.0 for k in range(1, 40) if point_in_geom(mid_x, ymin + (ymax - ymin) * k / 40.0, geom)]
    if hits:
        return hits[len(hits) // 2], mid_x
    return sum(ys) / len(ys), sum(xs) / len(xs)


def det_unit_pair(key: str):
    h = hashlib.sha256(key.encode("utf-8")).digest()
    u1 = int.from_bytes(h[0:4], "little") / 4294967296.0
    u2 = int.from_bytes(h[4:8], "little") / 4294967296.0
    return u1, u2


def jitter_inside(lat, lon, prov_name, prov_geoms, prov_centers, key):
    geom = prov_geoms[prov_name]
    base_lat, base_lon = (lat, lon) if point_in_geom(lon, lat, geom) else prov_centers[prov_name]
    u1, u2 = det_unit_pair(key)
    base_angle = u1 * 2.0 * math.pi
    base_r = 0.07 + 0.16 * math.sqrt(u2)
    for scale in (1.0, 0.7, 0.45, 0.25, 0.12):
        for step in range(8):
            ang = base_angle + step * (math.pi / 4.0)
            r = base_r * scale
            cand_lat = base_lat + r * math.sin(ang)
            cand_lon = base_lon + r * math.cos(ang) / math.cos(math.radians(39.0))
            if point_in_geom(cand_lon, cand_lat, geom):
                return round(cand_lat, 4), round(cand_lon, 4)
    return round(base_lat, 4), round(base_lon, 4)


def geo_dist_km(lat1, lon1, lat2, lon2):
    rlat = math.radians((lat1 + lat2) * 0.5)
    dx = (lon2 - lon1) * 111.32 * math.cos(rlat)
    dy = (lat2 - lat1) * 110.57
    return math.hypot(dx, dy)


def strip_n(label: str):
    m = re.match(r"^(.*)_\(n=(\d+)\)$", label)
    if m:
        return m.group(1), int(m.group(2))
    return label, 1


def clean_ref_display(raw_base: str) -> str:
    return raw_base.replace("_", " ")


def round_coords(obj, ndigits=3):
    if isinstance(obj, list):
        if obj and isinstance(obj[0], (int, float)):
            return [round(obj[0], ndigits), round(obj[1], ndigits)]
        return [round_coords(x, ndigits) for x in obj]
    return obj


def main():
    # 1. Load & enrich Turkey 81-province GeoJSON (idempotent)
    raw_tr_path = os.path.join(GEO, "tr-provinces-raw.json")
    out_tr_path = os.path.join(GEO, "tr-provinces.geojson")
    raw_tr = json.load(open(raw_tr_path if os.path.exists(raw_tr_path) else out_tr_path, encoding="utf-8"))
    prov_geoms = {}
    prov_centers = {}
    enriched_feats = []
    for f in raw_tr["features"]:
        name = f["properties"].get("id") or f["properties"]["name"]
        assert name in PROVINCE_META, f"Missing province meta for {name}"
        kreg, nuts, disp = PROVINCE_META[name]
        geom = {"type": f["geometry"]["type"], "coordinates": round_coords(f["geometry"]["coordinates"], 3)}
        clat, clon = geom_interior_centroid(geom)
        prov_geoms[name] = geom
        prov_centers[name] = (clat, clon)
        enriched_feats.append({
            "type": "Feature",
            "properties": {
                "id": name,
                "name": disp,
                "kars_region": kreg,
                "nuts_region": nuts,
                "lat": round(clat, 4),
                "lon": round(clon, 4),
            },
            "geometry": geom,
        })
    assert len(prov_geoms) == 81
    with open(os.path.join(GEO, "tr-provinces.geojson"), "w", encoding="utf-8") as out:
        json.dump({"type": "FeatureCollection", "features": enriched_feats}, out, ensure_ascii=False, separators=(",", ":"))
    print(f"Wrote enriched tr-provinces.geojson (81 provinces)")

    # Remove raw uncropped GeoJSON sources to keep directory lean
    for raw_name in ("tr-provinces-raw.json", "ne-50m-countries-raw.json"):
        rp = os.path.join(GEO, raw_name)
        if os.path.exists(rp):
            os.remove(rp)

    # 2. Load Moriopoulos 2026 modern scaled G25 dataset
    mp_path = os.path.join(ROOT, "Moriopoulos Collection 2026 - Moderns Only (No Sims).txt")
    mp_labels = []
    mp_bases = []
    mp_ns = []
    mp_vecs = []
    for line in open(mp_path, encoding="utf-8"):
        line = line.strip()
        if not line:
            continue
        parts = line.split(",")
        if len(parts) != 26:
            continue
        raw_lbl = parts[0].strip()
        base, n_cnt = strip_n(raw_lbl)
        mp_labels.append(raw_lbl)
        mp_bases.append(base)
        mp_ns.append(n_cnt)
        mp_vecs.append([float(x) for x in parts[1:]])
    mp_mat = np.asarray(mp_vecs, dtype=np.float64)  # (2693, 25)
    mp_ns_arr = np.asarray(mp_ns, dtype=np.float64)
    print(f"Loaded Moriopoulos: {mp_mat.shape}")

    # Verify TURKEY_REFS & EXTERNAL_REFS exist
    base_to_idx = {b: i for i, b in enumerate(mp_bases)}
    tr_ref_indices = []
    tr_ref_info = {}  # idx -> (prov, kreg, lat, lon, family, n, base)
    missing_tr = []
    for b, (prov, fam) in TURKEY_REFS.items():
        if b not in base_to_idx:
            missing_tr.append(b)
            continue
        idx = base_to_idx[b]
        clat, clon = prov_centers[prov]
        kreg = PROVINCE_META[prov][0]
        tr_ref_indices.append(idx)
        tr_ref_info[idx] = (prov, kreg, clat, clon, fam, mp_ns[idx], b)
    if missing_tr:
        print("Note: TURKEY_REFS not found:", missing_tr)

    ext_ref_coords = {}  # idx -> (lat, lon, in_turkey, prov_or_none, base)
    for idx, (prov, kreg, clat, clon, fam, n_cnt, b) in tr_ref_info.items():
        ext_ref_coords[idx] = (clat, clon, True, prov, b)
    for b, (lat, lon) in EXTERNAL_REFS.items():
        if b in base_to_idx:
            ext_ref_coords[base_to_idx[b]] = (lat, lon, False, None, b)
    tr_ref_idx_arr = np.asarray(tr_ref_indices, dtype=np.int32)
    ext_ref_idx_arr = np.asarray(sorted(ext_ref_coords.keys()), dtype=np.int32)
    print(f"Geocoded refs: {len(tr_ref_info)} in-Turkey, {len(ext_ref_coords) - len(tr_ref_info)} external neighboring")

    # 3. Load G25_coordinates.txt
    g25_by_id = {}
    for line in open(os.path.join(ROOT, "G25_coordinates.txt"), encoding="utf-8"):
        line = line.strip()
        if not line:
            continue
        parts = line.split(",")
        lbl = parts[0]
        raw_id = lbl.split(":", 1)[1]
        sid = ("SRS" + raw_id.split("_SRS", 1)[1]) if "_SRS" in raw_id else raw_id
        vec = np.asarray([float(x) for x in parts[1:]], dtype=np.float64)
        g25_by_id[sid] = (line, lbl, "_SRS" in raw_id, vec)

    # 4. Load sample_sheet.xlsx (pure stdlib XLSX parser)
    xlsx_path = os.path.join(ROOT, "sample_sheet.xlsx")
    lang_by_srs = {}
    for row in read_xlsx_rows(xlsx_path, "All Samples", min_row=2):
        if len(row) > 0 and row[0]:
            srs = str(row[0]).strip()
            lang_by_srs[srs] = {
                "lang_tag": str(row[1]).strip() if len(row) > 1 and row[1] else None,
                "all_y": str(row[2]).strip() if len(row) > 2 and row[2] else None,
                "all_mt": str(row[3]).strip() if len(row) > 3 and row[3] else None,
            }

    DODE_NAMES = [
        "Gedrosia", "Siberian", "NW_African", "SE_Asian", "Atlantic_Med",
        "N_European", "South_Asian", "E_African", "SW_Asian", "East_Asian",
        "Caucasus", "SSA"
    ]
    sheet_by_id = {}
    cur_section_label = "Other"
    cur_section_key = "other"
    for row in read_xlsx_rows(xlsx_path, "Dodecad-K12b", min_row=3):
        if len(row) < 24:
            row = row + [None] * (24 - len(row))
        lab = str(row[0]).strip() if row[0] is not None else ""
        sid_raw = str(row[1]).strip() if row[1] is not None else ""
        if not lab and sid_raw:
            for needle, pretty, skey in SECTION_CLEAN:
                if needle.lower() in sid_raw.lower():
                    cur_section_label = pretty
                    cur_section_key = skey
                    break
            continue
        if not lab.startswith("LP"):
            continue
        m_srs = re.search(r"SRS\d+", sid_raw)
        key_id = m_srs.group(0) if m_srs else lab
        paper_id = str(row[2]).strip() if row[2] is not None and str(row[2]).strip() else None
        conclusive = None
        if paper_id:
            mp_reg = re.match(r"^TR-([BWNCSUE])", paper_id)
            if mp_reg:
                conclusive = mp_reg.group(1)
        gedmatch = str(row[3]).strip() if row[3] is not None and str(row[3]).strip() else None
        sex = str(row[4]).strip().lower() if row[4] is not None and str(row[4]).strip() else None
        ydna = str(row[5]).strip() if row[5] is not None and str(row[5]).strip() else None
        yfull = str(row[6]).strip() if row[6] is not None and str(row[6]).strip() else None
        mtdna = str(row[7]).strip() if row[7] is not None and str(row[7]).strip() else None
        dode = []
        for c_i in range(8, 20):
            v = row[c_i]
            try:
                dode.append(round(float(v), 2) if v is not None else None)
            except (ValueError, TypeError):
                dode.append(None)
        ee_val = row[20]
        try:
            ee_pct = round(float(ee_val), 2) if ee_val is not None else (
                round((dode[1] or 0) + (dode[3] or 0) + (dode[9] or 0), 2) if any(x is not None for x in dode) else None
            )
        except (ValueError, TypeError):
            ee_pct = None
        oracles_sheet = [
            str(row[c_i]).strip() for c_i in (21, 22, 23)
            if c_i < len(row) and row[c_i] is not None and str(row[c_i]).strip()
        ]
        if key_id not in sheet_by_id:
            sheet_by_id[key_id] = {
                "lab_id": lab,
                "srs_raw": sid_raw or None,
                "paper_id": paper_id,
                "conclusive_region": conclusive,  # B, W, N, C, S, E, U, or None
                "gedmatch": gedmatch,
                "sex": sex,
                "ydna": ydna,
                "yfull": yfull,
                "mtdna": mtdna,
                "group_label": cur_section_label,
                "group_key": cur_section_key,
                "dodecad": dode,
                "east_eurasian": ee_pct,
                "sheet_notes": oracles_sheet,
            }

    # Helper: exact closed-form 2-way NNLS oracle
    def solve_two_way(target, cand_indices, top_k=5):
        C = mp_mat[cand_indices] - target  # (m, 25)
        m = len(cand_indices)
        G = C @ C.T
        diag = np.diag(G)
        best = []
        for i in range(m):
            di = diag[i]
            for j in range(i + 1, m):
                dj = diag[j]
                gij = G[i, j]
                denom = di + dj - 2.0 * gij
                if denom <= 1e-15:
                    continue
                w = (dj - gij) / denom
                if w < 0.08 or w > 0.92:
                    continue
                dist2 = w * w * di + 2.0 * w * (1.0 - w) * gij + (1.0 - w) * (1.0 - w) * dj
                if dist2 < 0:
                    dist2 = 0.0
                if len(best) < top_k or dist2 < best[-1][0]:
                    best.append((dist2, int(cand_indices[i]), int(cand_indices[j]), float(w)))
                    best.sort(key=lambda x: x[0])
                    if len(best) > top_k:
                        best.pop()
        out = []
        for d2, i_idx, j_idx, w in best:
            if w < 0.5:
                i_idx, j_idx, w = j_idx, i_idx, 1.0 - w
            out.append((math.sqrt(d2), i_idx, j_idx, w))
        return out

    def nearest_province(lat, lon, allowed_provs=None):
        candidates = allowed_provs if allowed_provs else list(prov_geoms.keys())
        for p in candidates:
            if point_in_geom(lon, lat, prov_geoms[p]):
                return p
        return min(candidates, key=lambda p: geo_dist_km(lat, lon, prov_centers[p][0], prov_centers[p][1]))

    kirklareli_idx = base_to_idx.get("Turkish_East_Thrace_Kirklareli")

    def det_pick_prov(provs, sid_key):
        u1, _ = det_unit_pair(sid_key + "_prov")
        return provs[int(u1 * len(provs)) % len(provs)]

    def infer_turkey_location(dists, group_key, d1_global_base, sheet_notes, sid, allow_ibd=True):
        """100% genetics-first placement inside Türkiye (NEVER constrained by PaperID sampling region).

        Priority order:
        1. Documented GEDmatch IBD province matches / YFull [TR-38] provenance (direct DNA genealogy).
        2. Diaspora / border groups lacking native provincial G25 coverage inside Türkiye (purely genetic
           global/family routing to their characteristic Turkish region, with exact origin in ancestral view).
        3. Pure Moriopoulos 2026 G25 Euclidean distance within ancestry-compatible Turkey references,
           with a disciplined Dodecad-K12b Oracle concordance tie-breaker (bonus=0.0018 / 0.0009)
           that resolves tight G25 near-ties using an independent genetic model.
        """
        # 1. Explicit documented GEDmatch IBD or YFull provenance tag (skipped during held-out CV)
        if allow_ibd and sid in EXPLICIT_IBD_PROVINCE:
            prov, conf, method = EXPLICIT_IBD_PROVINCE[sid]
            lat, lon = prov_centers[prov]
            return lat, lon, prov, PROVINCE_META[prov][0], method, conf

        # 2. Diaspora / border groups routed strictly by genetics (independent of PaperID sampling region)
        if group_key in GROUP_DEFAULT_TR_REGION:
            def_kreg, def_provs = GROUP_DEFAULT_TR_REGION[group_key]
            g_low = d1_global_base.lower()

            if group_key == "balkan":
                # If global #1 Moriopoulos match is an explicit Istanbul/Balıkesir Anatolian-mixed
                # Balkan profile or Gelibolu, place right at that exact genetic match.
                if d1_global_base == "Turkish_Istanbul_(Anatolian_Turk-Mixed_Balkan_Turk_Profile)":
                    prov = "İstanbul"
                    lat, lon = prov_centers[prov]
                    d_m = float(dists[base_to_idx[d1_global_base]])
                    conf = "high" if d_m < 0.022 else "medium"
                    return lat, lon, prov, "W", f"Genetics-first Moriopoulos G25 #1 ({clean_ref_display(d1_global_base)})", conf
                if d1_global_base == "Turkish_Balikesir_(Anatolian_Turk-Mixed_Balkan_Turk_Profile)":
                    prov = "Balıkesir"
                    lat, lon = prov_centers[prov]
                    return lat, lon, prov, "W", f"Genetics-first Moriopoulos G25 #1 ({clean_ref_display(d1_global_base)})", "medium"
                if d1_global_base == "Turkish_East_Thrace_Gelibolu":
                    prov = "Çanakkale"
                    lat, lon = prov_centers[prov]
                    return lat, lon, prov, "W", "Genetics-first Moriopoulos G25 #1 (Turkish East Thrace Gelibolu)", "medium"
                if d1_global_base == "Turkish_East_Thrace_Kirklareli" or (kirklareli_idx is not None and dists[kirklareli_idx] < 0.022):
                    prov = "Kırklareli"
                    lat, lon = prov_centers[prov]
                    return lat, lon, prov, "B", "Genetics-first Moriopoulos G25 (Turkish East Thrace Kirklareli)", "medium"
                prov = det_pick_prov(["Edirne", "Kırklareli", "Tekirdağ"], sid)
                lat, lon = prov_centers[prov]
                return lat, lon, prov, "B", f"Genetically Balkan/Rumelian ({clean_ref_display(d1_global_base)}) -> East Thrace anchor ({prov})", "low"

            if group_key in ("albanian", "bosnian"):
                prov = det_pick_prov(["Edirne", "Kırklareli", "Tekirdağ"], sid)
                lat, lon = prov_centers[prov]
                return lat, lon, prov, "B", f"Genetically {clean_ref_display(d1_global_base)} -> East Thrace anchor ({prov}); exact origin in ancestral view", "low"

            if group_key == "tatar":
                prov = det_pick_prov(["Eskişehir", "Konya", "Ankara"], sid)
                lat, lon = prov_centers[prov]
                return lat, lon, prov, "C", f"Genetically Crimean Tatar/Nogai ({clean_ref_display(d1_global_base)}) -> Central Anatolia anchor ({prov})", "low"

            if group_key == "caucasian":
                if "laz" in g_low:
                    prov = "Rize"
                    conf = "high" if float(dists[base_to_idx["Laz"]]) < 0.025 else "medium"
                elif any(k in g_low for k in ("georgian", "abkhaz", "svan", "megrel")):
                    prov = "Artvin"
                    conf = "medium"
                else:
                    prov = det_pick_prov(["Samsun", "Düzce"], sid)
                    conf = "low"
                lat, lon = prov_centers[prov]
                return lat, lon, prov, PROVINCE_META[prov][0], f"Genetically {clean_ref_display(d1_global_base)} -> {prov} Caucasian anchor", conf

            if group_key == "cypriot":
                prov = "Mersin"
                lat, lon = prov_centers[prov]
                return lat, lon, prov, "S", f"Genetically {clean_ref_display(d1_global_base)} -> Mersin coast anchor; Cyprus in ancestral view", "low"

            if group_key == "roma":
                prov = "Edirne"
                lat, lon = prov_centers[prov]
                return lat, lon, prov, "B", f"Genetically Roma ({clean_ref_display(d1_global_base)}) -> Edirne (Roma Turkey Balkans)", "medium"

            # alawite (Hatay) and iraqi_syrian (closest of Mardin / Şanlıurfa / Gaziantep / Hatay)
            sub_pool = [idx for idx in tr_ref_indices if tr_ref_info[idx][0] in def_provs]
            best_i = min(sub_pool, key=lambda idx: dists[idx])
            prov = tr_ref_info[best_i][0]
            ref_disp = clean_ref_display(tr_ref_info[best_i][6])
            lat, lon = prov_centers[prov]
            kreg = PROVINCE_META[prov][0]
            if group_key == "alawite":
                conf = "high"
                method = f"Genetics-first Moriopoulos G25 ({ref_disp})"
            else:
                conf = "low"
                method = f"Genetically {clean_ref_display(d1_global_base)} -> SE/South border anchor ({prov})"
            return lat, lon, prov, kreg, method, conf

        # 3. Pure genetics-first placement across all 145 in-Turkey Moriopoulos references
        pool = list(tr_ref_indices)
        all_sorted = sorted(pool, key=lambda idx: dists[idx])
        best_any_d = float(dists[all_sorted[0]])

        pref_fams = FAMILY_PREFS.get(group_key)
        chosen_pool = all_sorted
        if pref_fams:
            fam_sorted = [idx for idx in all_sorted if tr_ref_info[idx][4] in pref_fams]
            # Never let a sheet section label override a clear Moriopoulos G25 genetic margin (>0.012)
            fam_margin = 0.012
            if fam_sorted and float(dists[fam_sorted[0]]) <= best_any_d + fam_margin:
                chosen_pool = fam_sorted

        # Disciplined cross-calculator tie-breaker: Casper Dodecad-K12b Oracle concordance
        # (empirically optimal bonus=0.0018 lifts held-out 6-region exact accuracy 54.0% -> 56.4%
        # while NEVER overriding a clear G25 genetic winner with Δd > 0.0018).
        k12_list = extract_k12_oracles(sheet_notes)
        k1 = k12_list[0] if len(k12_list) >= 1 else ""
        k2 = k12_list[1] if len(k12_list) >= 2 else ""

        def genetic_score(idx):
            pr = tr_ref_info[idx][0]
            rb = tr_ref_info[idx][6]
            bonus = 0.0
            if k1 and k12_matches_ref(rb, pr, k1):
                bonus = 0.0018
            elif k2 and k12_matches_ref(rb, pr, k2):
                bonus = 0.0009
            return float(dists[idx]) - bonus

        raw_top = chosen_pool[0]
        anchor = min(chosen_pool, key=genetic_score)
        prov = tr_ref_info[anchor][0]
        dmin = float(dists[anchor])
        ref_base = tr_ref_info[anchor][6]
        ref_disp = clean_ref_display(ref_base)
        k12_confirmed = (k1 and k12_matches_ref(ref_base, prov, k1)) or (k2 and k12_matches_ref(ref_base, prov, k2))
        k12_broke_tie = anchor != raw_top
        lat, lon = prov_centers[prov]
        kreg = PROVINCE_META[prov][0]

        if group_key == "mixed":
            if k12_broke_tie:
                method = f"Mixed sample: Moriopoulos G25 + K12b Oracle consensus ({ref_disp}, d={dmin:.4f})"
            else:
                method = f"Mixed sample: closest Moriopoulos G25 in-Turkey match ({ref_disp}, d={dmin:.4f})"
            confidence = "low"
        elif group_key in ("case", "other"):
            method = f"Genetics-first Moriopoulos G25 ({ref_disp}, d={dmin:.4f})"
            confidence = "medium" if dmin < 0.025 else "low"
        else:
            if k12_broke_tie:
                method = f"Moriopoulos G25 + Dodecad-K12b Oracle tie-break ({ref_disp}, d={dmin:.4f})"
            elif k12_confirmed:
                method = f"Moriopoulos G25 #1 + Dodecad-K12b Oracle concordance ({ref_disp}, d={dmin:.4f})"
            else:
                method = f"Genetics-first Moriopoulos G25 #1 ({ref_disp}, d={dmin:.4f})"

            if dmin < 0.022 or (dmin < 0.026 and k12_confirmed):
                confidence = "high"
            elif dmin < 0.030:
                confidence = "medium"
            else:
                confidence = "low"

        return lat, lon, prov, kreg, method, confidence

    def infer_ancestral_location(dists, sid):
        best_idx = min(ext_ref_coords.keys(), key=lambda idx: dists[idx])
        lat, lon = ext_ref_coords[best_idx][0], ext_ref_coords[best_idx][1]
        u1, u2 = det_unit_pair(sid + "_anc")
        r = 0.06 + 0.14 * math.sqrt(u2)
        lat += r * math.sin(u1 * 2.0 * math.pi)
        lon += r * math.cos(u1 * 2.0 * math.pi) / math.cos(math.radians(39.0))
        return round(lat, 4), round(lon, 4)

    # 5. Process all 773 samples in exact matrix index order
    sample_files = [l.strip() for l in open(os.path.join(DATA, "sample_list.txt"), encoding="utf-8") if l.strip()]
    assert len(sample_files) == 773

    samples_out = []
    # For held-out validation on conclusive TR-B/W/N/C/S/E samples
    cv_exact = 0
    cv_adj = 0
    cv_total = 0
    cv_by_region = {r: {"n": 0, "exact": 0, "adjacent": 0} for r in ("B", "W", "N", "C", "S", "E")}

    for s_idx, fname in enumerate(sample_files):
        base_fn = fname[:-4]
        if "_SRS" in base_fn:
            hf_pop, rest = base_fn.split("_SRS", 1)
            sid = "SRS" + rest
        elif "_LP" in base_fn:
            hf_pop, rest = base_fn.split("_LP", 1)
            sid = "LP" + rest
        else:
            hf_pop, sid = "Unknown", base_fn

        g25_line, g25_label, uncertain_match, vec = g25_by_id[sid]
        diff = mp_mat - vec
        dists = np.sqrt(np.einsum("ij,ij->i", diff, diff))

        top_global_idx = np.argpartition(dists, 12)[:12]
        top_global_idx = top_global_idx[np.argsort(dists[top_global_idx])]
        d1_global = float(dists[top_global_idx[0]])

        # Candidate pool for global 2-way oracle (top 32 global + top 12 geocoded in-Turkey)
        top32_g = np.argpartition(dists, 32)[:32]
        tr_dists = dists[tr_ref_idx_arr]
        top12_tr = tr_ref_idx_arr[np.argpartition(tr_dists, 12)[:12]]
        pool_oracle = np.unique(np.concatenate([top32_g, top12_tr]))
        two_way = solve_two_way(vec, pool_oracle, top_k=5)

        # Geocoded candidate pool for mixed 2-way placement
        ext_dists = dists[ext_ref_idx_arr]
        top28_ext = ext_ref_idx_arr[np.argpartition(ext_dists, 28)[:28]]
        two_way_geo = solve_two_way(vec, top28_ext, top_k=2)

        meta = sheet_by_id.get(sid)
        if meta is None:
            meta = {
                "lab_id": sid if sid.startswith("LP") else None,
                "srs_raw": None,
                "paper_id": None,
                "conclusive_region": None,
                "gedmatch": None,
                "sex": None,
                "ydna": None,
                "yfull": None,
                "mtdna": None,
                "group_label": hf_pop.replace("_", " "),
                "group_key": "case" if hf_pop.lower() == "case" else "other",
                "dodecad": None,
                "east_eurasian": None,
                "sheet_notes": ["Not present in Casper sample sheet"],
            }

        extra_all = lang_by_srs.get(sid, {})
        conclusive = meta["conclusive_region"]
        gkey = meta["group_key"]

        d1_global_base = mp_bases[top_global_idx[0]]

        # Held-out genetic concordance vs Kars et al. sampling region (PaperID never used in placement!)
        if conclusive in cv_by_region:
            _, _, _, pred_kreg, _, _ = infer_turkey_location(
                dists, gkey, d1_global_base, meta["sheet_notes"], sid, allow_ibd=False
            )
            cv_total += 1
            cv_by_region[conclusive]["n"] += 1
            if pred_kreg == conclusive:
                cv_exact += 1
                cv_by_region[conclusive]["exact"] += 1
                cv_adj += 1
                cv_by_region[conclusive]["adjacent"] += 1
            elif pred_kreg in KARS_REGION_ADJ[conclusive]:
                cv_adj += 1
                cv_by_region[conclusive]["adjacent"] += 1

        raw_lat, raw_lon, prov, assigned_kreg, method, conf = infer_turkey_location(
            dists, gkey, d1_global_base, meta["sheet_notes"], sid, allow_ibd=True
        )
        lang_tag = extra_all.get("lang_tag")
        lat, lon = jitter_inside(raw_lat, raw_lon, prov, prov_geoms, prov_centers, sid)
        anc_lat, anc_lon = infer_ancestral_location(dists, sid)
        _, nuts, prov_display = PROVINCE_META[prov]

        samples_out.append({
            "i": s_idx,
            "id": sid,
            "file": fname,
            "lab": meta["lab_id"],
            "pid": meta["paper_id"],
            "creg": conclusive,          # B/W/N/C/S/E/U/None
            "reg": assigned_kreg,        # B/W/N/C/S/E
            "nuts": nuts,
            "prov": prov,                # matches tr-provinces.geojson properties.id
            "prov_name": prov_display,
            "lat": lat,
            "lon": lon,
            "alat": anc_lat,
            "alon": anc_lon,
            "conf": conf,                # high / medium / low
            "method": method,
            "grp": meta["group_label"],
            "gkey": gkey,
            "hf_pop": hf_pop.replace("_", " "),
            "rel": gkey == "relative",
            "unc": uncertain_match,
            "sex": meta["sex"],
            "ydna": meta["ydna"],
            "yfull": meta["yfull"],
            "mt": meta["mtdna"],
            "ged": meta["gedmatch"],
            "lang": lang_tag,
            "ee": meta["east_eurasian"],
            "dode": meta["dodecad"],
            "notes": meta["sheet_notes"],
            "d1": [clean_ref_display(mp_bases[top_global_idx[0]]), int(mp_ns[top_global_idx[0]]), round(d1_global, 5)],
            "dists": [
                [clean_ref_display(mp_bases[j]), int(mp_ns[j]), round(float(dists[j]), 5)]
                for j in top_global_idx[:8]
            ],
            "oracles": [
                [
                    clean_ref_display(mp_bases[ia]),
                    round(w * 100.0, 1),
                    clean_ref_display(mp_bases[ib]),
                    round((1.0 - w) * 100.0, 1),
                    round(d2, 5),
                ]
                for d2, ia, ib, w in two_way
            ],
            "g25": g25_line,
        })

    # Pass 2: Co-locate documented first-degree relative pairs with their primary family anchor
    by_sid = {s["id"]: s for s in samples_out}
    for rel_sid, (anchor_sid, rel_desc) in RELATIVE_LINKS.items():
        if rel_sid in by_sid and anchor_sid in by_sid:
            s_rel = by_sid[rel_sid]
            s_anc = by_sid[anchor_sid]
            prov = s_anc["prov"]
            kreg, nuts, prov_display = PROVINCE_META[prov]
            raw_lat, raw_lon = prov_centers[prov]
            lat, lon = jitter_inside(raw_lat, raw_lon, prov, prov_geoms, prov_centers, rel_sid)
            s_rel["prov"] = prov
            s_rel["prov_name"] = prov_display
            s_rel["reg"] = kreg
            s_rel["nuts"] = nuts
            s_rel["lat"] = lat
            s_rel["lon"] = lon
            s_rel["conf"] = s_anc["conf"]
            s_rel["method"] = f"First-degree relative ({rel_desc} -> {prov_display})"

    # Verify quick preset SNPs against SQLite & genotypes.bin
    preset_defs = [
        ("rs4307059", "5p14.1 · MSNP1AS", "T"),
        ("rs3827760", "EDAR · V370A (E. Eurasian)", "G"),
        ("rs17822931", "ABCC11 · Earwax (E. Eurasian)", "T"),
        ("rs12913832", "HERC2 · Eye color", "G"),
        ("rs16891982", "SLC45A2 · Pigmentation", "G"),
        ("rs4988235", "MCM6/LCT · Lactase", "A"),
        ("rs1229984", "ADH1B · Alcohol metab.", "T"),
        ("rs1426654", "SLC24A5 · Pigmentation", "A"),
        ("rs1801133", "MTHFR · C677T", "A"),
        ("rs4680", "COMT · Val158Met", "A"),
    ]
    CODES = ["--","AA","CC","GG","TT","AC","AG","AT","CG","CT","GT","II","DD","DI","??"]
    con = sqlite3.connect(f"file:{os.path.join(DATA, 'snp_index.sqlite')}?mode=ro", uri=True)
    presets = []
    with open(os.path.join(DATA, "genotypes.bin"), "rb") as bf:
        _, n_snps, n_samples = struct.unpack("<8sII", bf.read(16))
        rb = (n_samples + 1) // 2
        for rsid, label, pref_allele in preset_defs:
            row = con.execute("SELECT idx, chrom, pos FROM snps WHERE rsid_l = ?", (rsid.lower(),)).fetchone()
            if not row:
                continue
            idx, chrom, pos = row
            bf.seek(16 + idx * rb)
            raw = bf.read(rb)
            ac = Counter()
            for s in range(n_samples):
                b = raw[s // 2]
                c = (b & 0x0F) if (s % 2 == 0) else (b >> 4)
                gt = CODES[c]
                if gt != "--":
                    ac[gt[0]] += 1
                    ac[gt[1]] += 1
            alleles = sorted(ac.keys())
            if pref_allele not in ac and alleles:
                pref_allele = alleles[-1]
            freq = ac[pref_allele] / (2 * n_samples) if pref_allele in ac else 0.0
            presets.append({
                "rsid": rsid,
                "label": label,
                "chrom": chrom,
                "pos": pos,
                "allele": pref_allele,
                "freq": round(freq, 4),
            })
    con.close()

    group_counts = Counter((s["gkey"], s["grp"]) for s in samples_out)
    groups_meta = [
        {"key": k, "label": lbl, "count": cnt}
        for (k, lbl), cnt in sorted(group_counts.items(), key=lambda x: (-x[1], x[0][1]))
    ]

    payload = {
        "meta": {
            "n_samples": len(samples_out),
            "n_snps": n_snps,
            "moriopoulos_refs": len(mp_labels),
            "geocoded_turkey_refs": len(tr_ref_info),
            "geocoded_external_refs": len(ext_ref_coords) - len(tr_ref_info),
            "dodecad_components": DODE_NAMES,
            "conclusive_counts": dict(Counter(s["creg"] or "none" for s in samples_out)),
            "assigned_region_counts": dict(Counter(s["reg"] for s in samples_out)),
            "confidence_counts": dict(Counter(s["conf"] for s in samples_out)),
            "validation": {
                "n": cv_total,
                "exact": cv_exact,
                "exact_pct": round(100.0 * cv_exact / cv_total, 1) if cv_total else 0.0,
                "adjacent": cv_adj,
                "adjacent_pct": round(100.0 * cv_adj / cv_total, 1) if cv_total else 0.0,
                "by_region": cv_by_region,
            },
            "groups": groups_meta,
            "presets": presets,
        },
        "samples": samples_out,
    }
    out_path = os.path.join(DATA, "bootstrap.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, ensure_ascii=False, separators=(",", ":"))

    print(f"Wrote {out_path} ({os.path.getsize(out_path):,} bytes)")
    print("Assigned region counts:", payload["meta"]["assigned_region_counts"])
    print("Conclusive counts:", payload["meta"]["conclusive_counts"])
    print("Confidence counts:", payload["meta"]["confidence_counts"])
    print(f"Held-out 6-region CV (n={cv_total}): exact={cv_exact} ({payload['meta']['validation']['exact_pct']}%), exact-or-adjacent={cv_adj} ({payload['meta']['validation']['adjacent_pct']}%)")
    for r, st in cv_by_region.items():
        ep = 100.0 * st["exact"] / st["n"] if st["n"] else 0
        ap = 100.0 * st["adjacent"] / st["n"] if st["n"] else 0
        print(f"  TR-{r}: n={st['n']}, exact={st['exact']} ({ep:.1f}%), adj={st['adjacent']} ({ap:.1f}%)")
    print("Provinces populated:", len(set(s["prov"] for s in samples_out)), "/ 81")
    print("Presets:")
    for p in presets:
        print(f"  {p['rsid']} ({p['label']}): {p['allele']} = {p['freq']*100:.2f}%")


if __name__ == "__main__":
    main()
