#!/bin/sh
#*******Zum Ersetzen von text in Dateien
#**** Example:
#****perl -pi -e 's/find/replace/g' Anwendungsdatei.dat

#*** update date
perl -pi -e 's/2021-02-23/2023-01-17/g' *.html */*.html

#*** change links to new file names
# perl -pi -e 's/Grants.html/Grants1.html/g' *.html */*.html

#*** move locally new *.html files with new file names
#mv ./Grants.html ./Grants1.html
#mv ./Group.html ./Group1.html
#mv ./home.html ./home1.html
#mv ./menue.html ./menue1.html
#mv ./Research.html ./Research1.html
#mv ./Talks.html ./Talks1.html
#mv ./Teaching.html ./Teaching1.html

#*** remove remote old *.html files
#mv -f /Volumes/kochb/public_html/*.html /Volumes/kochb/public_html/old/
#mv -f /Volumes/kochb/public_html/Teachingf/*.html /Volumes/kochb/public_html/old/Teachingf

#***
#cp *.html /Volumes/kochb/public_html/
#cp Teachingf/*.html /Volumes/kochb/public_html/Teachingf/
#cp  Bilder/*.png /Volumes/kochb/public_html/Bilder/
#cp  Dokumente/*17.jpg  /Volumes/kochb/public_html/Dokumente/
#cp  Dokumente/*19.pdf  /Volumes/kochb/public_html/Dokumente/
#cp -n Dokumente/Teaching/*15.docx /Volumes/kochb/public_html/Dokumente/Teaching/
