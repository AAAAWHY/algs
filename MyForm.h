#pragma once
#include "mainFile.h"

namespace boostUI {

    using namespace System;
    using namespace System::ComponentModel;
    using namespace System::Collections;
    using namespace System::Windows::Forms;
    using namespace System::Data;
    using namespace System::Drawing;

    public ref class MyForm : public System::Windows::Forms::Form
    {
    public:
        MyForm(void)
        {
            InitializeComponent();
        }

    protected:
        ~MyForm()
        {
            if (components)
            {
                delete components;
            }
        }

    private:
        System::Windows::Forms::RichTextBox^ richTextBox1;
        System::Windows::Forms::TreeView^ treeView1;
        System::Windows::Forms::ToolStrip^ toolStrip1;
    private: System::Windows::Forms::ToolStripButton^ создатьToolStripButton;
    private: System::Windows::Forms::ToolStripButton^ открытьToolStripButton;
    private: System::Windows::Forms::ToolStripButton^ сохранитьToolStripButton;
    private: System::Windows::Forms::ToolStripButton^ печатьToolStripButton;
    private: System::Windows::Forms::ToolStripSeparator^ toolStripSeparator;
    private: System::Windows::Forms::ToolStripButton^ вырезатьToolStripButton;
    private: System::Windows::Forms::ToolStripButton^ копироватьToolStripButton;
    private: System::Windows::Forms::ToolStripButton^ вставкаToolStripButton;
    private: System::Windows::Forms::ToolStripSeparator^ toolStripSeparator1;
    private: System::Windows::Forms::ToolStripButton^ справкаToolStripButton;
    private: System::Windows::Forms::ToolStripButton^ toolStripButtonOpenFile;

    private: System::Windows::Forms::ToolStripButton^ toolStripButton2;
    private: System::Windows::Forms::ToolStripButton^ toolStripButton3;
    private: System::Windows::Forms::ToolStripButton^ toolStripButton4;
           System::ComponentModel::Container^ components;

#pragma region Windows Form Designer generated code
           void InitializeComponent(void)
           {
               System::Windows::Forms::TreeNode^ treeNode1 = (gcnew System::Windows::Forms::TreeNode(L"Нормальный закон"));
               System::Windows::Forms::TreeNode^ treeNode2 = (gcnew System::Windows::Forms::TreeNode(L"Закон Вейбулла"));
               System::Windows::Forms::TreeNode^ treeNode3 = (gcnew System::Windows::Forms::TreeNode(L"Метод максимального правдоподобия", gcnew cli::array< System::Windows::Forms::TreeNode^  >(2) {
                   treeNode1,
                       treeNode2
               }));
               System::Windows::Forms::TreeNode^ treeNode4 = (gcnew System::Windows::Forms::TreeNode(L"Нормальный закон"));
               System::Windows::Forms::TreeNode^ treeNode5 = (gcnew System::Windows::Forms::TreeNode(L"Закон Вейбулла"));
               System::Windows::Forms::TreeNode^ treeNode6 = (gcnew System::Windows::Forms::TreeNode(L"Метод наименьших квадратов", gcnew cli::array< System::Windows::Forms::TreeNode^  >(2) {
                   treeNode4,
                       treeNode5
               }));
               System::Windows::Forms::TreeNode^ treeNode7 = (gcnew System::Windows::Forms::TreeNode(L"Параметрические методы", gcnew cli::array< System::Windows::Forms::TreeNode^  >(2) {
                   treeNode3,
                       treeNode6
               }));
               System::Windows::Forms::TreeNode^ treeNode8 = (gcnew System::Windows::Forms::TreeNode(L"Регрессионный анализ"));
               System::Windows::Forms::TreeNode^ treeNode9 = (gcnew System::Windows::Forms::TreeNode(L"Статистическое оценивание", gcnew cli::array< System::Windows::Forms::TreeNode^  >(2) {
                   treeNode7,
                       treeNode8
               }));
               System::Windows::Forms::TreeNode^ treeNode10 = (gcnew System::Windows::Forms::TreeNode(L"Таблица"));
               System::Windows::Forms::TreeNode^ treeNode11 = (gcnew System::Windows::Forms::TreeNode(L"Оценка квантилей"));
               System::Windows::Forms::TreeNode^ treeNode12 = (gcnew System::Windows::Forms::TreeNode(L"Объёмы для оценки дисперсии"));
               System::Windows::Forms::TreeNode^ treeNode13 = (gcnew System::Windows::Forms::TreeNode(L"Планирование испытаний", gcnew cli::array< System::Windows::Forms::TreeNode^  >(3) {
                   treeNode10,
                       treeNode11, treeNode12
               }));
               System::Windows::Forms::TreeNode^ treeNode14 = (gcnew System::Windows::Forms::TreeNode(L"Критерий Граббса"));
               System::Windows::Forms::TreeNode^ treeNode15 = (gcnew System::Windows::Forms::TreeNode(L"Критерии аномальности", gcnew cli::array< System::Windows::Forms::TreeNode^  >(1) { treeNode14 }));
               System::Windows::Forms::TreeNode^ treeNode16 = (gcnew System::Windows::Forms::TreeNode(L"Критерий Стьюдента однородности средних"));
               System::Windows::Forms::TreeNode^ treeNode17 = (gcnew System::Windows::Forms::TreeNode(L"Однофакторный дисперсионный анализ"));
               System::Windows::Forms::TreeNode^ treeNode18 = (gcnew System::Windows::Forms::TreeNode(L"Критерии однородности", gcnew cli::array< System::Windows::Forms::TreeNode^  >(2) {
                   treeNode16,
                       treeNode17
               }));
               System::Windows::Forms::TreeNode^ treeNode19 = (gcnew System::Windows::Forms::TreeNode(L" Критерий Шапиро-Уилка"));
               System::Windows::Forms::TreeNode^ treeNode20 = (gcnew System::Windows::Forms::TreeNode(L"Критерии согласия", gcnew cli::array< System::Windows::Forms::TreeNode^  >(1) { treeNode19 }));
               System::Windows::Forms::TreeNode^ treeNode21 = (gcnew System::Windows::Forms::TreeNode(L"Параметрические критерии", gcnew cli::array< System::Windows::Forms::TreeNode^  >(3) {
                   treeNode15,
                       treeNode18, treeNode20
               }));
               System::Windows::Forms::TreeNode^ treeNode22 = (gcnew System::Windows::Forms::TreeNode(L"Двухвыборочный критерий Уилкоксона"));
               System::Windows::Forms::TreeNode^ treeNode23 = (gcnew System::Windows::Forms::TreeNode(L"Критерий Бартлета"));
               System::Windows::Forms::TreeNode^ treeNode24 = (gcnew System::Windows::Forms::TreeNode(L"Непараметрические критерии", gcnew cli::array< System::Windows::Forms::TreeNode^  >(2) {
                   treeNode22,
                       treeNode23
               }));
               System::Windows::Forms::TreeNode^ treeNode25 = (gcnew System::Windows::Forms::TreeNode(L"Проверка статистических гипотез", gcnew cli::array< System::Windows::Forms::TreeNode^  >(2) {
                   treeNode21,
                       treeNode24
               }));
               System::Windows::Forms::TreeNode^ treeNode26 = (gcnew System::Windows::Forms::TreeNode(L"Статистический анализ", gcnew cli::array< System::Windows::Forms::TreeNode^  >(3) {
                   treeNode9,
                       treeNode13, treeNode25
               }));
               System::ComponentModel::ComponentResourceManager^ resources = (gcnew System::ComponentModel::ComponentResourceManager(MyForm::typeid));
               this->richTextBox1 = (gcnew System::Windows::Forms::RichTextBox());
               this->treeView1 = (gcnew System::Windows::Forms::TreeView());
               this->toolStrip1 = (gcnew System::Windows::Forms::ToolStrip());
               this->создатьToolStripButton = (gcnew System::Windows::Forms::ToolStripButton());
               this->открытьToolStripButton = (gcnew System::Windows::Forms::ToolStripButton());
               this->сохранитьToolStripButton = (gcnew System::Windows::Forms::ToolStripButton());
               this->печатьToolStripButton = (gcnew System::Windows::Forms::ToolStripButton());
               this->toolStripSeparator = (gcnew System::Windows::Forms::ToolStripSeparator());
               this->вырезатьToolStripButton = (gcnew System::Windows::Forms::ToolStripButton());
               this->копироватьToolStripButton = (gcnew System::Windows::Forms::ToolStripButton());
               this->вставкаToolStripButton = (gcnew System::Windows::Forms::ToolStripButton());
               this->toolStripSeparator1 = (gcnew System::Windows::Forms::ToolStripSeparator());
               this->справкаToolStripButton = (gcnew System::Windows::Forms::ToolStripButton());
               this->toolStripButtonOpenFile = (gcnew System::Windows::Forms::ToolStripButton());
               this->toolStripButton2 = (gcnew System::Windows::Forms::ToolStripButton());
               this->toolStripButton3 = (gcnew System::Windows::Forms::ToolStripButton());
               this->toolStripButton4 = (gcnew System::Windows::Forms::ToolStripButton());
               this->toolStrip1->SuspendLayout();
               this->SuspendLayout();
               // 
               // richTextBox1
               // 
               this->richTextBox1->Location = System::Drawing::Point(663, 71);
               this->richTextBox1->Margin = System::Windows::Forms::Padding(5, 4, 5, 4);
               this->richTextBox1->Name = L"richTextBox1";
               this->richTextBox1->Size = System::Drawing::Size(1560, 1090);
               this->richTextBox1->TabIndex = 2;
               this->richTextBox1->Text = L"";
               // 
               // treeView1
               // 
               this->treeView1->Location = System::Drawing::Point(21, 71);
               this->treeView1->Margin = System::Windows::Forms::Padding(5, 4, 5, 4);
               this->treeView1->Name = L"treeView1";
               treeNode1->Name = L"treeView33";
               treeNode1->Tag = L"MLE_Normal";
               treeNode1->Text = L"Нормальный закон";
               treeNode2->Name = L"treeView34";
               treeNode2->Tag = L"MLE_Weibull";
               treeNode2->Text = L"Закон Вейбулла";
               treeNode3->Name = L"treeView31";
               treeNode3->Text = L"Метод максимального правдоподобия";
               treeNode4->Name = L"treeView35";
               treeNode4->Tag = L"MLS_Normal";
               treeNode4->Text = L"Нормальный закон";
               treeNode5->Name = L"treeView36";
               treeNode5->Tag = L"MLS_Weibull";
               treeNode5->Text = L"Закон Вейбулла";
               treeNode6->Name = L"treeView32";
               treeNode6->Text = L"Метод наименьших квадратов";
               treeNode7->Name = L"treeView2";
               treeNode7->Text = L"Параметрические методы";
               treeNode8->Name = L"Узел3";
               treeNode8->Text = L"Регрессионный анализ";
               treeNode9->Name = L"treeView1";
               treeNode9->Text = L"Статистическое оценивание";
               treeNode10->Name = L"Узел7";
               treeNode10->Text = L"Таблица";
               treeNode11->Name = L"Узел8";
               treeNode11->Text = L"Оценка квантилей";
               treeNode12->Name = L"Узел9";
               treeNode12->Text = L"Объёмы для оценки дисперсии";
               treeNode13->Name = L"Узел6";
               treeNode13->Text = L"Планирование испытаний";
               treeNode14->Name = L"Узел18";
               treeNode14->Tag = L"Grabbs";
               treeNode14->Text = L"Критерий Граббса";
               treeNode15->Name = L"Узел13";
               treeNode15->Text = L"Критерии аномальности";
               treeNode16->Name = L"Узел20";
               treeNode16->Tag = L"TStudent";
               treeNode16->Text = L"Критерий Стьюдента однородности средних";
               treeNode17->Name = L"Узел21";
               treeNode17->Tag = L"Anova";
               treeNode17->Text = L"Однофакторный дисперсионный анализ";
               treeNode18->Name = L"Узел16";
               treeNode18->Text = L"Критерии однородности";
               treeNode19->Name = L"Узел23";
               treeNode19->Tag = L"Shapiro";
               treeNode19->Text = L" Критерий Шапиро-Уилка";
               treeNode20->Name = L"Узел17";
               treeNode20->Text = L"Критерии согласия";
               treeNode21->Name = L"Узел11";
               treeNode21->Text = L"Параметрические критерии";
               treeNode22->Name = L"Узел28";
               treeNode22->Tag = L"Wilcoxon";
               treeNode22->Text = L"Двухвыборочный критерий Уилкоксона";
               treeNode23->Name = L"Узел4";
               treeNode23->Tag = L"Bartlet";
               treeNode23->Text = L"Критерий Бартлета";
               treeNode24->Name = L"Узел12";
               treeNode24->Text = L"Непараметрические критерии";
               treeNode25->Name = L"Узел10";
               treeNode25->Text = L"Проверка статистических гипотез";
               treeNode26->Name = L"treeView0";
               treeNode26->Text = L"Статистический анализ";
               this->treeView1->Nodes->AddRange(gcnew cli::array< System::Windows::Forms::TreeNode^  >(1) { treeNode26 });
               this->treeView1->Size = System::Drawing::Size(627, 1084);
               this->treeView1->TabIndex = 1;
               this->treeView1->AfterSelect += gcnew System::Windows::Forms::TreeViewEventHandler(this, &MyForm::treeView1_AfterSelect);
               // 
               // toolStrip1
               // 
               this->toolStrip1->ImageScalingSize = System::Drawing::Size(20, 20);
               this->toolStrip1->Items->AddRange(gcnew cli::array< System::Windows::Forms::ToolStripItem^  >(4) {
                   this->toolStripButtonOpenFile,
                       this->toolStripButton2, this->toolStripButton3, this->toolStripButton4
               });
               // 
               // toolStripButtonOpenFile
               // 
               this->toolStripButtonOpenFile->Image = nullptr;
               this->toolStripButtonOpenFile->ImageTransparentColor = System::Drawing::Color::Magenta;
               this->toolStripButtonOpenFile->Name = L"toolStripButtonOpenFile";
               this->toolStripButtonOpenFile->Size = System::Drawing::Size(138, 41);
               this->toolStripButtonOpenFile->Text = L"LoadInp";
               this->toolStripButtonOpenFile->Click += gcnew System::EventHandler(this, &MyForm::toolStripButton1_Click);
               // 
               // toolStripButton2
               // 
               this->toolStripButtonOpenFile->Image = nullptr;
               this->toolStripButton2->ImageTransparentColor = System::Drawing::Color::Magenta;
               this->toolStripButton2->Name = L"toolStripButton2";
               this->toolStripButton2->Size = System::Drawing::Size(144, 41);
               this->toolStripButton2->Text = L"LoadOut";
               this->toolStripButton2->Click += gcnew System::EventHandler(this, &MyForm::toolStripButton2_Click);
               // 
               // toolStripButton3
               // 
               this->toolStripButtonOpenFile->Image = nullptr;
               this->toolStripButton3->ImageTransparentColor = System::Drawing::Color::Magenta;
               this->toolStripButton3->Name = L"toolStripButton3";
               this->toolStripButton3->Size = System::Drawing::Size(86, 41);
               this->toolStripButton3->Text = L"Test";
               this->toolStripButton3->Click += gcnew System::EventHandler(this, &MyForm::toolStripButton3_Click);
               // 
               // toolStripButton4
               // 
               this->toolStripButtonOpenFile->Image = nullptr;
               this->toolStripButton4->ImageTransparentColor = System::Drawing::Color::Magenta;
               this->toolStripButton4->Name = L"toolStripButton4";
               this->toolStripButton4->Size = System::Drawing::Size(102, 41);
               this->toolStripButton4->Text = L"Clear";
               this->toolStripButton4->Click += gcnew System::EventHandler(this, &MyForm::toolStripButton4_Click);
               // 
               // MyForm
               // 
               this->AutoScaleDimensions = System::Drawing::SizeF(14, 29);
               this->AutoScaleMode = System::Windows::Forms::AutoScaleMode::Font;
               this->ClientSize = System::Drawing::Size(2254, 1191);
               this->Controls->Add(this->richTextBox1);
               this->Controls->Add(this->treeView1);
               this->Controls->Add(this->toolStrip1);
               this->Margin = System::Windows::Forms::Padding(5, 4, 5, 4);
               this->Name = L"MyForm";
               this->Text = L"MyForm";
               this->toolStrip1->ResumeLayout(false);
               this->toolStrip1->PerformLayout();
               this->ResumeLayout(false);
               this->PerformLayout();

           }
#pragma endregion
    private: System::Void toolStripButton1_Click(System::Object^ sender, System::EventArgs^ e) {
        String^ fff = treeView1->SelectedNode->Tag->ToString();
        if (fff == "") fff = "empty";;
        String^ filePath = fff + ".inp";
        richTextBox1->Text = System::IO::File::ReadAllText(filePath);
    }
    private: System::Void toolStripButton2_Click(System::Object^ sender, System::EventArgs^ e) {
        String^ fff = treeView1->SelectedNode->Tag->ToString();
        if (fff == "") fff = "empty";;
        String^ filePath = fff + ".out";
        richTextBox1->Text = System::IO::File::ReadAllText(filePath);
    }
    private: System::Void toolStripButton4_Click(System::Object^ sender, System::EventArgs^ e) {
        richTextBox1->Clear();
    }
    private: System::Void toolStripButton3_Click(System::Object^ sender, System::EventArgs^ e) {
        String^ fff = treeView1->SelectedNode->Tag->ToString();
        if (fff == "") return;
        if (fff == "MLE_Normal")
        {
            run_lab1();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }

        else if (fff == "MLE_Weibull")
        {
            run_lab2();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }

        else if (fff == "MLS_Normal")
        {
            run_lab3();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }


        else if (fff == "MLS_Weibull")
        {
            run_lab4();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }

        else if (fff == "Grabbs")
        {
            run_grubbs();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }


        else if (fff == "TStudent")
        {
            run_student_test();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }

        else if (fff == "Anova")
        {
            run_kruskal_wallis();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }

        else if (fff == "Shapiro")
        {
            run_shapiro();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }

        else if (fff == "Wilcoxon")
        {
            run_wilcoxon();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }
        else if (fff == "Bartlet") {
            run_bartlett();
            richTextBox1->Clear();
            richTextBox1->Text = System::IO::File::ReadAllText(fff + ".out");
        }

    }
    private: System::Void treeView1_AfterSelect(System::Object^ sender, System::Windows::Forms::TreeViewEventArgs^ e) {
    }
    };
}