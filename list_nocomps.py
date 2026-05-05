import sqlite3

conn = sqlite3.connect('wombatpipeline.db')
cursor = conn.cursor()

# Get all targets with apphot='nocomps'
cursor.execute('''
    SELECT date, target_name, filter, num_images
    FROM target
    WHERE apphot = 'nocomps'
    ORDER BY date, target_name, filter
''')

rows = cursor.fetchall()
print(f"Found {len(rows)} targets with apphot='nocomps':\n")
for row in rows:
    print(f"{row[0]} | {row[1]:20s} | {row[2]:2s} | {row[3]:3d} images")

conn.close()
